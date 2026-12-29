#!/usr/bin/env bash
# Use with MESA 4b42b0c0. Run each trial in a new directory.
set -euo pipefail
: "${MESA_DIR:?Set MESA_DIR to the built checkout}"
case_dir=$MESA_DIR/star/test_suite/20M_pre_ms_to_core_collapse
dest=${1:?Usage: run.sh NEW_DIR [carbon|hot] [timed_steps] [network.net]}
stage=${2:-carbon}
steps=${3:-10}
net=${4:-mesa_128.net}
[[ $steps =~ ^[1-9][0-9]*$ && $net =~ ^[a-zA-Z0-9_]+\.net$ ]]
case $stage in
    carbon) phase=inlist_to_lgTmax; model=after_core_c_burn.mod; first=1458 ;;
    hot) phase=inlist_to_cc; model=lgTmax.mod; first=1936 ;;
    *) echo 'Expected carbon or hot' >&2; exit 2 ;;
esac
mkdir "$dest"
cd "$dest"
cp "$case_dir"/inlist* "$case_dir"/*.list .
cp "${phase}_header" inlist
cp "$case_dir/standard_$model" "$model"
# Use default rates in all runs. Disable PGSTAR in the headless build.
sed -i -E "
    s/approx21_cr60_plus_co56.net/$net/
    /num_special_rate_factors = 2/,/filename_of_special_rate\\(2\\)/d
    s/pgstar_flag = .true./pgstar_flag = .false./
    s/save_pgstar_files_when_terminate = .true./save_pgstar_files_when_terminate = .false./
    s/terminal_interval + = 10/terminal_interval = 1/
" inlist_common
if [[ $stage == hot ]]; then
    sed -i 's/op_split_burn = .false./op_split_burn = .true./' inlist_common
fi
sed -i -E "
    s/max_model_number = [0-9]+/max_model_number = $((first+steps))/
    s/save_model_when_terminate = .true./save_model_when_terminate = .false./
    s/required_termination_code_string = .*/required_termination_code_string = 'max_model_number'/
    /^&star_job/a first_model_for_timing = $first, list_net_reactions = .true.
" "$phase"
export OMP_NUM_THREADS=8 OMP_WAIT_POLICY=ACTIVE OPENBLAS_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1
/usr/bin/time -v taskset -c 0-7 "${EXE:-$case_dir/build/bin/star}" >log 2>&1
grep -F 'termination code: max_model_number' log
grep -E 'start timing|solver_iterations|^ +(matrix|burn|net|total|mlt) +[0-9]|retries, steps|Elapsed|Maximum resident' log
