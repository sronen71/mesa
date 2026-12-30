// One MESA driver thread owns the CUDA stream. CPU workers never call CUDA.
// Plans and allocations are retained between steps. Failed launches leave the
// host composition alone so that MESA can integrate the original input instead.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

#include "plan.h"
#include "zone.cuh"
#undef D

extern "C" const int _binary_plan_bin_start[];
namespace {
struct Context {
    int wave = 0, capacity = 0;
    cudaStream_t stream = nullptr;
    cudaEvent_t start = nullptr, end = nullptr;
    int *plan = nullptr;
    double *tables = nullptr, *input = nullptr, *scratch = nullptr, *output = nullptr;
    void release_buffers() {
        cudaFree(input);
        cudaFree(output);
        cudaFree(scratch);
        input = output = scratch = nullptr;
        capacity = 0;
    }
    ~Context() {
        if (stream) {
            release_buffers();
            cudaFree(plan);
            cudaFree(tables);
            cudaEventDestroy(start);
            cudaEventDestroy(end);
            cudaStreamDestroy(stream);
        }
    }
};
Context ctx;
constexpr size_t input_size = (3 + N + M + 10 * NW) * sizeof(double);
constexpr size_t output_size = (N + 10) * sizeof(double);
#define CHECK_CUDA(call)                                                                                   \
    do {                                                                                                   \
        cudaError_t e = (call);                                                                            \
        if (e != cudaSuccess) {                                                                            \
            fprintf(stderr, "GPU fallback at line %d: %s\n", __LINE__, cudaGetErrorString(e));             \
            return -int(e);                                                                                \
        }                                                                                                  \
    } while (0)
} // namespace
extern "C" int stellar_gpu_init(int zones, double eps, double odescal, double dt) {
    if (eps != constants[8] || odescal != constants[9] || !(dt > 0.) || zones < 1)
        return -1;
    if (!ctx.wave) {
        int device, blocks, sms;
        CHECK_CUDA(cudaGetDevice(&device));
        CHECK_CUDA(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, device));
        CHECK_CUDA(cudaFuncSetAttribute(integrate, cudaFuncAttributeMaxDynamicSharedMemorySize, SHMEM));
        CHECK_CUDA(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&blocks, integrate, THREADS, SHMEM));
        if (blocks < 1)
            return -1;
        CHECK_CUDA(cudaStreamCreateWithFlags(&ctx.stream, cudaStreamNonBlocking));
        CHECK_CUDA(cudaEventCreate(&ctx.start));
        CHECK_CUDA(cudaEventCreate(&ctx.end));
        CHECK_CUDA(cudaMalloc(&ctx.plan, PLAN_BYTES));
        CHECK_CUDA(cudaMalloc(&ctx.tables, sizeof(constants)));
        CHECK_CUDA(cudaMemcpy(ctx.plan, _binary_plan_bin_start, PLAN_BYTES, cudaMemcpyHostToDevice));
        ctx.wave = blocks * sms;
    }
    if (zones > ctx.capacity) {
        ctx.release_buffers();
        int cap = ((zones + ctx.wave - 1) / ctx.wave) * ctx.wave;
        CHECK_CUDA(cudaMalloc(&ctx.input, cap * input_size));
        CHECK_CUDA(cudaMalloc(&ctx.output, cap * output_size));
        CHECK_CUDA(cudaMalloc(&ctx.scratch, cap * size_t(NNZ + M) * sizeof(double)));
        ctx.capacity = cap;
    }
    constants[10] = dt;
    CHECK_CUDA(
        cudaMemcpyAsync(ctx.tables, constants, sizeof(constants), cudaMemcpyHostToDevice, ctx.stream));
    return ctx.wave;
}

extern "C" int stellar_gpu_run(int zones, const double *host_in, double *host_out, int limit,
                               double *seconds) {
    if (zones <= 0 || zones > ctx.capacity || limit < 1)
        return -1;
    // A hard step cap is an upper bound. Multipliers on internal
    // work use 64-bit integers even for very permissive host controls.
    CHECK_CUDA(cudaMemcpyAsync(ctx.input, host_in, zones * input_size, cudaMemcpyHostToDevice, ctx.stream));
    CHECK_CUDA(cudaEventRecord(ctx.start, ctx.stream));
    integrate<<<zones, THREADS, SHMEM, ctx.stream>>>(ctx.plan, ctx.tables, ctx.input, ctx.scratch,
                                                     ctx.output, limit);
    CHECK_CUDA(cudaGetLastError());
    CHECK_CUDA(cudaEventRecord(ctx.end, ctx.stream));
    CHECK_CUDA(
        cudaMemcpyAsync(host_out, ctx.output, zones * output_size, cudaMemcpyDeviceToHost, ctx.stream));
    CHECK_CUDA(cudaStreamSynchronize(ctx.stream));
    float ms;
    CHECK_CUDA(cudaEventElapsedTime(&ms, ctx.start, ctx.end));
    *seconds = ms * 1.e-3;
    return 0;
}
