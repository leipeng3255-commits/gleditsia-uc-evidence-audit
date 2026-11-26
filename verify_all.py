"""Verify frozen inputs and clinical results, optionally rerunning every resampling fit."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/"scripts"))
from baseline import Dataset, logistic

def read_results(project):
    path=project/"results/sensitivity_full_precision.csv"
    data=pd.read_csv(path).set_index(["analysis","term","metric"]).value
    if len(data)!=115 or not data.index.is_unique or not np.isfinite(data).all():
        raise ValueError("Invalid clinical output")
    return data

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recompute",action="store_true",help="Run the frozen Python and R analyses in a temporary directory")
    args=parser.parse_args()
    frozen=json.loads((BASE/"frozen_input_sha256.json").read_text())
    actual={str(p.relative_to(BASE)) for p in (BASE/"inputs").rglob("*") if p.is_file() and not p.name.startswith(".")}
    assert actual==set(frozen)
    for name,sha in frozen.items():
        assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==sha,name
    digest=hashlib.sha256((BASE/"results/sensitivity_full_precision.csv").read_bytes()).hexdigest()
    assert (BASE/"reported_result_sha256.txt").read_text().split()[0]==digest
    reported=read_results(BASE)
    displayed=pd.read_csv(BASE/"results/sensitivity_84_vs_121_summary.csv",dtype=str).set_index(["analysis","term","metric"]).value
    assert displayed.index.equals(reported.index) and all(f"{v:.4f}"==displayed[k] for k,v in reported.items())
    d=Dataset()
    a,b=d.score(d.strict),d.score(~d.strict)
    betas=[logistic(d.design(s),d.y)[0][-1] for s in (a,b)]
    assert abs(betas[0]-betas[1]-reported["original","contrast","delta"])<1e-10
    assert abs(np.corrcoef(a[d.mask],b[d.mask])[0,1]-.9380515366093817)<1e-10
    for name in ("original","LOCO_A","LOCO_B","anchors_removed"):
        draws=pd.read_csv(BASE/"results"/(name+"_paired.csv.gz"))
        assert len(draws)==5000 and np.isfinite(draws.select_dtypes("number")).all().all()
        assert np.allclose(draws.delta,draws.strict_beta-draws.remainder_beta,atol=1e-11,rtol=0)
        expect=reported[name,"contrast","delta_boot_lo"],reported[name,"contrast","delta_boot_hi"]
        assert np.allclose(draws.delta.quantile([.025,.975]),expect,rtol=0,atol=1e-11)
    block=pd.read_csv(BASE/"results/compound_block_draws.csv.gz")
    assert len(block)==2000 and np.isfinite(block.select_dtypes("number")).all().all()
    assert np.allclose(block.delta.quantile([.025,.975]),[reported["compound_block","contrast","delta_reference_lo"],reported["compound_block","contrast","delta_reference_hi"]],atol=1e-11,rtol=0)
    if args.recompute:
        with TemporaryDirectory() as tmp:
            dst=Path(tmp)
            for name in ("inputs","scripts"):
                shutil.copytree(BASE/name,dst/name)
            (dst/"results").mkdir()
            for cmd in ([sys.executable,"scripts/run_sensitivity_84_vs_121.py"],["Rscript","scripts/check_clinical.R"]):
                subprocess.run(cmd,cwd=dst,check=True,stdout=subprocess.DEVNULL)
            replay=read_results(dst)
            assert replay.index.equals(reported.index)
            np.testing.assert_allclose(replay,reported,atol=1e-9,rtol=1e-9)
    print(f"PASS | {len(frozen)} frozen inputs | {len(reported)} statistics | 542 participants | 83 events | full Python/R replay: {args.recompute}")

if __name__=="__main__":
    main()
