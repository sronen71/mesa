"""Construct benchmark inputs from Laplace et al. Zenodo 5556959 profiles.

A profile stores one state, without MESA's previous step and control memory.
This is a test of a burn or a short numerical restart, not a continuation of
the authors' original calculation. No abundances are seeded or normalized.
"""
import argparse
import hashlib
import json
import re
import tarfile
from pathlib import Path

import numpy as np

from retain import net_species

YEAR = 31557600
RSUN = 6.957e10
LSUN = 3.828e33
PROFILES_MD5 = "ed434e51d391e3738c5fa1f832268d8a"


def write_snapshot(out, tag, fields, names, model, age, z, teff, dt):
    out.mkdir(exist_ok=True, parents=True)
    n = len(names)
    net = {21: "approx21.net", 128: "mesa_128.net", 204: "mesa_204.net"}[n]
    x = np.column_stack([fields[name] for name in names])
    nz = len(x)
    dq = 10.0 ** fields["logdq"]
    if len(set(names)) != n or not np.array_equal(fields["zone"], np.arange(1,nz+1)):
        raise ValueError("Inconsistent profile columns")
    if x.min() < 0 or max(abs(x.sum(axis=1) - 1)) > 1e-8:
        raise ValueError("Source mass fractions are not normalized")
    np.testing.assert_allclose(fields["q"], np.cumsum(dq[::-1])[::-1], atol=1e-10, rtol=0)
    np.testing.assert_allclose(fields["temperature"], 10**fields["logT"], rtol=1e-12)
    np.testing.assert_allclose(fields["radius"], 10**fields["logR"], rtol=1e-12)
    header = {
        "version_number": "'archive-profile'",
        "M/Msun": fields["mass"][0],
        "model_number": int(model),
        "star_age": age,
        "initial_z": z,
        "n_shells": nz,
        "net_name": repr(net),
        "species": n,
        "Teff": teff,
    }
    a = np.column_stack(
        (fields["zone"], np.log(10.) * fields["logRho"], np.log(fields["temperature"]),
         np.log(fields["radius"]*RSUN), fields["luminosity"]*LSUN, dq,
         fields["velocity"], 10**fields["log_conv_vel"], x)
    )
    if not np.isfinite(a).all() or not np.all(dq > 0):
        raise ValueError("Invalid stellar state")
    with (out / f"{tag}.mod").open("w") as f:
        # file_type bits 3 and 5 give the velocity and convection fields.
        print(" 40\n",file=f)
        for key, value in header.items():
            print(f"{key:>36} {value}",file=f)
        print("\n   lnd lnT lnR L dq v mlt_vc",*names,file=f)
        np.savetxt(f,a,fmt=['%d'] + ['%.17e']*(a.shape[1]-1))
        print("",file=f)
    state = dict(model=int(model), year=float(age), dt=float(dt), net=net, zones=nz, mass=float(fields["mass"][0]),
                 min_velocity=float(np.min(fields["velocity"])),max_temperature=float(np.max(fields["temperature"])),
                 surface_pressure=float(fields["pressure"][0]),surface_temperature=float(fields["temperature"][0]))
    (out / f"{tag}.json").write_text(json.dumps(state, indent=2)+"\n")
    with (out / f"{tag}.in").open("w") as f:
        for mode in (0,95):
            print(0,dt,1e-5,1e-5,mode,1,file=f)
    print(tag, model, nz, net, dt)


def load_oxygen(prefix, out, targets=()):
    with np.load(prefix.parent / (prefix.name + "-profile.npz")) as profile, np.load(
        prefix.parent / (prefix.name + "-o_depl.npz")) as history:
        names = profile.files[profile.files.index("neut"):profile.files.index("ni56")+1]
        if len(names) != 21 or "cr56" not in names:
            raise ValueError("Unexpected early network")
        mass = profile["mass"][0]
        teff = (profile["luminosity"][0]*LSUN/(4*np.pi*5.670374419e-5*(RSUN*profile["radius"][0])**2))**0.25
        if not np.isclose(mass,history["star_mass"][-1],rtol=1e-10):
            raise ValueError("Profile and history endpoints disagree")
        # The grid is at solar composition. Time at the handoff is reset,
        # as in the published runs, to resolve very small physical intervals.
        write_snapshot(out, prefix.name+"-oxygen", profile, names, history["model_number"][-1],
                       0., 0.0142, teff, 10**history["log_dt"][-1]*YEAR)

        for target in targets:
            # Common input for both binaries, including the unmodified stock
            # build. Keep the archived mesh and thermodynamics byte-for-byte
            # identical through the conversion. Only proton labels coincide.
            net = Path(__file__).resolve().parents[3] / "data/net_data/nets" / f"mesa_{target}.net"
            expanded = net_species(net)
            if len(expanded) != target or set(names) - set(expanded) != {"prot"} or "h1" not in expanded:
                raise ValueError("Expansion would lose a physical species")
            fields = dict(profile)
            for key in expanded:
                if key not in names:
                    fields[key] = np.zeros_like(fields["zone"])
            fields["h1"] = fields["h1"] + fields["prot"]
            write_snapshot(out, f"{prefix.name}-start{target}", fields, expanded,
                           history["model_number"][-1], 0., 0.0142, teff, 10**history["log_dt"][-1]*YEAR)


def load_final(prefix, out):
    with np.load(prefix.parent / (prefix.name + "-final.npz")) as profile, np.load(
        prefix.parent / (prefix.name + "-cc.npz")) as history:
        names=profile.files[profile.files.index("neut"):profile.files.index("zn64")+1]
        if len(names)!=128:
            raise ValueError("Expected a full 128-species profile")
        # Check that the profile really is the last history entry.
        if len(profile['zone'])!=history['num_zones'][-1]:
            raise ValueError("Wrong terminal mesh")
        for key, val in [('star_mass',profile['mass'][0]), ('center_ye', profile['ye'][-1]),
                         ('log_center_T',profile['logT'][-1]), ('log_center_Rho',profile['logRho'][-1])]:
            np.testing.assert_allclose(history[key][-1],val,rtol=1e-10)
        teff=(profile["luminosity"][0]*LSUN/(4*np.pi*5.670374419e-5*(RSUN*profile["radius"][0])**2))**0.25
        write_snapshot(out,prefix.name+'-final',profile,names,history["model_number"][-1],history["star_age"][-1],
                       0.0142,teff,10**history["log_dt"][-1]*YEAR)


def load_collapse(path, out):
    with path.open("rb") as f:
        if hashlib.file_digest(f,lambda:hashlib.md5(usedforsecurity=False)).hexdigest()!=PROFILES_MD5:
            raise ValueError("Check the pre-supernova archive against Zenodo")
    with tarfile.open(path,"r|gz") as arc:
        for member in arc:
            match = re.fullmatch(r"pre_supernova_models/profile_(single|binary)_M(\d+\.\d+)_128net.data",member.name)
            if not member.isfile() or not match:
                continue
            with arc.extractfile(member) as f:
                f.readline()
                header = dict(zip(f.readline().decode().split(),f.readline().decode().split(),strict=True))
                f.readline()
                f.readline()
                cols=f.readline().decode().split()
                data=np.loadtxt(f)
            if data.shape!=(int(header["num_zones"]),len(cols)):
                raise ValueError("Incomplete profile")
            # Selected abundances occur twice in this MESA output.
            fields={name:data[:,cols.index(name)] for name in set(cols)}
            names=cols[cols.index("neut"):cols.index("zn64")+1]
            if len(names)!=128:
                raise ValueError("Unexpected late network")
            write_snapshot(out,"-".join(match.groups())+"-collapse",fields,names,int(header["model_number"]),
                           float(header["star_age"]),float(header["initial_z"]),float(header["Teff"]),
                           float(header["time_step"])*YEAR)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--collapse",type=Path,help="Zenodo pre_supernova_models.tar.gz")
    parser.add_argument("--oxygen",type=Path,nargs="+",help="Prefixes from archive.py, e.g. series/single-20")
    parser.add_argument("--final",type=Path,nargs="+",help="Verified late endpoint from the same archive")
    parser.add_argument("--expand", type=int, nargs="+", choices=(128, 204), default=[],
                        help="Also make a common expanded checkpoint from each oxygen profile")
    a=parser.parse_args()
    if a.collapse:
        load_collapse(a.collapse,a.out)
    for prefix in a.final or []:
        load_final(prefix,a.out)
    for prefix in a.oxygen or []:
        load_oxygen(prefix,a.out,a.expand)


if __name__=="__main__":
    main()
