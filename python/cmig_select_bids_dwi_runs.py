#!/usr/bin/env python3
"""Choose the DWI run(s) and reverse-PE field map of one ABCD session from its scans.tsv.

Usage:
  cmig_select_bids_dwi_runs.py [--dwi_dir any|PA|AP] IN_DIR/sub-X/ses-Y
  cmig_select_bids_dwi_runs.py --direction NIFTI

Arguments:
  IN_DIR/sub-X/ses-Y
      the session's folder in the DWI input directory (its scans.tsv, dwi/ and fmap/ with their sidecars)
  --dwi_dir any|PA|AP
      the expected phase-encode direction of the main DWI; a DWI of the other direction is
      refused; default: any
  --direction NIFTI
      print the phase-encode direction (AP or PA) of a NIfTI with a json sidecar beside it,
      or nothing when it has none along A-P

Prints up_nifti, up_nifti2 (Philips second run, else empty), down_nifti, shim_match
(1/0 when the shims could be compared, else empty) and fmap_method (label, shim or time)
as shell assignments; exits 1 with the reason when the session cannot be processed.
Only runs with usable == 1 are used.
The reverse field map is an acq-dwi field map (dir-AP or dir-PA) whose
PhaseEncodingDirection is opposite the DWI's (same axis, other sign); a missing
PhaseEncodingDirection is not opposite.
Siemens/GE: the DWI is chosen by cmig_select_scan.m's rule (shortest notes when their
lengths differ, then the latest acq_time); its field map, among the usable ones of
opposite polarity, by cmig_select_bids_fmap.py.
Philips (no ShimSetting): runs are grouped by B0FieldSource, or, without one, by the latest
field map of opposite polarity acquired before them; a pair is exactly two usable runs of
one group with the same PhaseEncodingDirection and different bvecs, chosen by the same
rule (longest notes of the two, later run); its field map is a usable one of opposite
polarity labelled for the group, or for an unlabelled group the one that defines it.

Created:  10/05/2026 by Diliana Pecheva
Prev mod: 10/06/2026 by Diliana Pecheva
Prev mod: 11/02/2026 by Don Hagler
Last mod: 12/10/2026 by Don Hagler

Renamed from select_dwi_runs.py (abcd_preproc 81210b9)
"""

import argparse
import csv
import glob
import json
import os
import shlex
import sys

import numpy as np

from cmig_select_bids_fmap import select_fmap


class NotProcessable(Exception):
    pass


def read_scans(session_dir):
    """(DWI rows, acq-dwi field map rows) of the session's scans.tsv, each with its full path."""
    files = glob.glob(os.path.join(session_dir, "*_scans.tsv"))
    if len(files) != 1:
        raise NotProcessable(f"expected one scans.tsv in {session_dir}, found {len(files)}")
    with open(files[0]) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        r["path"] = os.path.join(session_dir, r["filename"])
    dwi = [r for r in rows if r["filename"].startswith("dwi/") and "_dwi.nii" in r["filename"]]
    fm = [r for r in rows if r["filename"].startswith("fmap/")
          and "_acq-dwi_dir-" in r["filename"] and "_epi.nii" in r["filename"]]
    return dwi, fm


def sidecar(r):
    with open(r["path"].split(".nii")[0] + ".json") as fh:
        return json.load(fh)


def usable(rows):
    return [r for r in rows if r.get("usable") == "1"]


def ped(r):
    """PhaseEncodingDirection of a row's sidecar, or ''."""
    return sidecar(r).get("PhaseEncodingDirection") or ""


def opposite(a, b):
    """True when two PhaseEncodingDirection values share an axis with opposite signs."""
    return bool(a) and bool(b) and a.rstrip("-") == b.rstrip("-") and a != b


def is_ap(r):
    return "_dir-AP_" in r["filename"]


def pe_direction(path):
    """'AP' (toward posterior) or 'PA' of a NIfTI: its sidecar's PhaseEncodingDirection
    through the image affine; '' when missing or not along A-P."""
    import nibabel as nib
    with open(path.split(".nii")[0] + ".json") as fh:
        pe = json.load(fh).get("PhaseEncodingDirection") or ""
    if not pe or pe[0] not in "ijk":
        return ""
    col = nib.load(path).affine[:3, "ijk".index(pe[0])]
    if abs(col[1]) <= 0.5 * np.linalg.norm(col):
        return ""
    sign = -1 if "-" in pe else 1
    return "AP" if sign * col[1] < 0 else "PA"


def check_dwi_dir(r, dwi_dir):
    """Refuse a main DWI whose direction is not dwi_dir (any: no check)."""
    if dwi_dir == "any":
        return
    d = pe_direction(r["path"])
    if d != dwi_dir:
        raise NotProcessable(f"DWI phase encoding {d or 'not A-P'}, expected {dwi_dir}")


def polarity_msg(pe, fm):
    """The refusal when no usable field map is opposite the DWI's polarity."""
    maps = sorted(set(f"{'AP' if is_ap(a) else 'PA'} {ped(a) or 'n/a'}" for a in fm))
    return f"no field map of opposite polarity (dwi {pe or 'n/a'}, {', '.join(maps)})"


def pick(cands, notes, time):
    """cmig_select_scan.m: shortest notes when their lengths differ, then the latest time."""
    lens = [len(notes(c)) for c in cands]
    if any(lens) and len(set(lens)) > 1:
        cands = [c for c, n in zip(cands, lens) if n == min(lens)]
    return max(cands, key=time)


def select_siemens_ge(dwi, fm, dwi_dir="any"):
    d = pick(usable(dwi), lambda r: r["notes"], lambda r: r["acq_time"])
    check_dwi_dir(d, dwi_dir)
    pe = ped(d)
    cands = [a for a in usable(fm) if opposite(ped(a), pe)]
    if not cands:
        aps = [a for a in fm if is_ap(a)]
        if not aps:
            raise NotProcessable("no AP field map")
        if not usable(aps):
            raise NotProcessable("no usable AP field map")
        raise NotProcessable(polarity_msg(pe, usable(fm)))
    path, method, match = select_fmap(sidecar(d), [(a["path"], sidecar(a)) for a in cands])
    return {"up_nifti": d["path"], "up_nifti2": "", "down_nifti": path,
            "shim_match": "" if match is None else str(int(match)), "fmap_method": method}


def philips_fmap(key, first_run, fm):
    """(path, method) of the usable field map of opposite polarity of a Philips group, or None."""
    if key.startswith("time:"):
        a = next(a for a in fm if a["filename"] == key[len("time:"):])
        return (a["path"], "time") if a.get("usable") == "1" else None
    pe = ped(first_run)
    cands = [(a["path"], sidecar(a)) for a in usable(fm)]
    cands = [c for c in cands if c[1].get("B0FieldIdentifier") == key
             and opposite(c[1].get("PhaseEncodingDirection") or "", pe)]
    return select_fmap(sidecar(first_run), cands)[:2] if cands else None


def select_philips(dwi, fm, dwi_dir="any"):
    groups = {}
    for r in dwi:
        key = sidecar(r).get("B0FieldSource")
        if not key:
            before = [a for a in fm if a["acq_time"] < r["acq_time"]]
            pe = ped(r)
            opp = [a for a in before if opposite(ped(a), pe)]
            # only AP maps of the same polarity before it: a group refused for polarity
            same = [a for a in before if is_ap(a)]
            if opp:
                key = "time:" + max(opp, key=lambda a: a["acq_time"])["filename"]
            elif same:
                key = "same:" + max(same, key=lambda a: a["acq_time"])["filename"]
            else:
                continue
        groups.setdefault(key, []).append(r)
    pairs, polarity = [], False
    for key, runs in groups.items():
        runs = sorted(usable(runs), key=lambda r: r["acq_time"])
        if len(runs) != 2:
            continue
        if key.startswith("same:") or ped(runs[0]) != ped(runs[1]):
            polarity = True
            continue
        fmap = philips_fmap(key, runs[0], fm)
        if fmap:
            pairs.append((runs, fmap))
        elif not key.startswith("time:") and any(
                sidecar(a).get("B0FieldIdentifier") == key for a in usable(fm) if is_ap(a)):
            polarity = True
    if not pairs:
        if polarity:
            raise NotProcessable("no two Philips DWI runs with an opposite-polarity field map")
        raise NotProcessable("no two usable Philips DWI runs with a usable AP field map of their own")
    (r1, r2), (down, method) = pick(pairs, lambda p: max((r["notes"] for r in p[0]), key=len),
                                    lambda p: p[0][1]["acq_time"])
    check_dwi_dir(r1, dwi_dir)
    b1, b2 = (np.loadtxt(r["path"].split(".nii")[0] + ".bvec") for r in (r1, r2))
    if b1.shape == b2.shape and np.allclose(b1, b2):
        raise NotProcessable(f"Philips runs {r1['filename']} and {r2['filename']} have the same bvecs")
    return {"up_nifti": r1["path"], "up_nifti2": r2["path"], "down_nifti": down,
            "shim_match": "", "fmap_method": method}


def select_runs(session_dir, dwi_dir="any"):
    """{up_nifti, up_nifti2, down_nifti, shim_match} for a session folder of the DWI input directory;
    dwi_dir: the main DWI's expected direction (any, PA or AP); raises NotProcessable with the reason."""
    dwi, fm = read_scans(session_dir)
    if not usable(dwi):
        raise NotProcessable("no usable DWI run")
    if not fm:
        raise NotProcessable("no AP field map")
    if "philips" in str(sidecar(dwi[0]).get("Manufacturer", "")).lower():
        return select_philips(dwi, fm, dwi_dir)
    return select_siemens_ge(dwi, fm, dwi_dir)


def main():
    ap = argparse.ArgumentParser(description=__doc__, usage=argparse.SUPPRESS,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("session_dir", nargs="?", help=argparse.SUPPRESS)
    ap.add_argument("--dwi_dir", default="any", choices=["any", "PA", "AP"], help=argparse.SUPPRESS)
    ap.add_argument("--direction", metavar="NIFTI", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if bool(args.session_dir) == bool(args.direction):
        ap.error("give a session folder or --direction")
    try:
        if args.direction:
            print(pe_direction(args.direction))
            return 0
        sel = select_runs(args.session_dir, args.dwi_dir)
    except (NotProcessable, OSError, ValueError, KeyError) as err:
        print(err)
        return 1
    for k, v in sel.items():
        print(f"{k}={shlex.quote(v)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
