"""Read the numerical histories in Laplace et al. (2021), Zenodo 5556959.

The published files contain Python pickles. No unpickling, imports from
the files or extraction to member-supplied paths are needed. The only
recognized payload is a packed, one-dimensional little-endian record array.
"""
import argparse
import hashlib
import pickletools
import re
import sys
import tarfile
from pathlib import Path

import numpy as np

ARCHIVE_MD5 = "71b3b9e90eec0baa9d84448587db70a0"
FILE = re.compile(
    r"mesa_models_cc_binary_single/(single|binary)/(\d+(?:[p.]\d+)?)/"
    r"(?:(he_depl|o_depl|cc)/(LOGS(?:1)?/history|profile_O_depl|profile_cc)|history_new)\.data\.pickle"
)
COLUMNS = (
    "model_number num_zones star_age star_mass log_dt num_iters num_retries num_backups "
    "log_center_T log_center_Rho center_ye center_o16 center_h1 center_he4 center_c12 "
    "si_core_mass fe_core_mass he_core_mass"
).split()


def records(stream):
    """Recognize the data descriptor and read the raw ndarray bytes as data."""
    digest = list(pickletools.genops(stream))
    if len(digest) != 4 or not re.fullmatch("[a-f0-9]{32}", digest[1][1]):
        raise ValueError("Unknown checksum preamble")
    ops = []
    for op, value, _ in pickletools.genops(stream):
        if op.name == "BINBYTES":
            payload = value
            break
        ops.append((op.name, value))
        if len(ops) > 20000:
            raise ValueError("Unrecognized record header")
    else:
        raise ValueError("Missing record data")
    if ops[0] != ("PROTO", 3) or ops[30][0] != 'BINPUT' or ops[29] != ("GLOBAL", "numpy dtype"):
        raise ValueError("Unknown NumPy data layout")
    count = ops[26][1]
    width = int(ops[31][1].removeprefix("V"))
    if width <= 0 or width % 8 or count * width != len(payload) or ("BINUNICODE", "<") not in ops:
        raise ValueError("Unexpected dtype or record size")
    names, types = {}, {}
    dtype = []
    j = 45
    while ops[j][0] == "BINUNICODE":
        names[ops[j + 1][1]] = ops[j][1]
        j += 2
    if len(names) != width // 8 or ops[j][0] != "TUPLE" or ops[j+4][0] != "MARK":
        raise ValueError("Unknown set of named columns")
    j += 5
    for index in range(width // 8):
        key = names[ops[j][1]]
        kind = ops[j+1][1]
        if kind == ops[30][1]:
            # New dtype entry. Otherwise the file refers to an earlier dtype.
            fmt = ops[j+2][1]
            if fmt not in ("f8", "i8"):
                raise ValueError("Unsupported numeric format")
            while ops[j][0] != "REDUCE":
                j += 1
            kind = ops[j+1][1]
            types[kind] = "<" + fmt
            while ops[j][0] != "BUILD":
                j += 1
            j += 1
        else:
            j += 2
        if ops[j][1] != 8 * index or ops[j+1][0] != "TUPLE2":
            raise ValueError("Non-contiguous columns")
        dtype.append((key, types[kind]))
        j += 3
    if ops[j][0] != "SETITEMS" or ops[j+1][1] != width or ops[-1][0] != "NEWFALSE":
        raise ValueError("Unsupported array layout")
    return np.frombuffer(payload, dtype=dtype)


def extract(stream, out):
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=stream, mode="r|gz", bufsize=1024 * 1024) as archive:
        for entry in archive:
            if not entry.isfile():
                continue
            match = FILE.fullmatch(entry.name)
            if not match:
                if entry.name.endswith(("history.data.pickle", "profile_O_depl.data.pickle")):
                    print("Skipped", entry.name, file=sys.stderr)
                continue
            group, mass, phase, dataset = match.groups()
            if not (0 < entry.size < 2**31):
                raise ValueError("Unsupported member size")
            if dataset == "profile_cc" and phase != "cc":
                continue
            profile = dataset in ("profile_O_depl", "profile_cc")
            kind = {"profile_O_depl": "profile", "profile_cc": "final", None: "combined"}.get(dataset, phase)
            name = f"{group}-{mass}-{kind}"
            target = out / (name + ".npz")
            if target.exists():
                continue
            with archive.extractfile(entry) as stream_member:
                data = records(stream_member)
                if profile:
                    keys = data.dtype.names
                else:
                    keys = COLUMNS
                values = {key: data[key].copy() for key in keys}
                del data
            if any(not np.isfinite(col).all() for col in values.values()):
                raise ValueError(f"Non-finite archived fields in {name}")
            if not profile and not np.array_equal(values["model_number"], values["model_number"].astype(np.int64)):
                raise ValueError("Malformed model numbers")
            with target.with_suffix(".partial").open("wb") as f:
                np.savez(f, **values)
            target.with_suffix(".partial").replace(target)
            print(name, len(values[keys[0]]), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    digest = hashlib.md5(usedforsecurity=False)
    with args.archive.open("rb") as stream:
        while chunk := stream.read(2**22):
            digest.update(chunk)
        if digest.hexdigest() != ARCHIVE_MD5:
            raise ValueError("The archive does not match Zenodo 5556959")
        stream.seek(0)
        extract(stream, args.out)


if __name__ == "__main__":
    main()
