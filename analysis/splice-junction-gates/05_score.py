#!/usr/bin/env python3
"""Score every construct with SpliceAI (five-model ensemble; [neither, acceptor, donor] per position) and Pangolin
(P(splice) head, ensembled over its heart, liver, brain and testis models) through the proto_tools wrappers, on CPU.
Reads DATA/<slug>/model/constructs.json; writes DATA/<slug>/model/scores.npz with, per construct, the SpliceAI
acceptor and donor tracks and the Pangolin tissue tracks (NaN outside the scored centre)."""
import json
import time

import numpy as np
from sjg import OWN

from proto_tools.tools.rna_splicing.pangolin.pangolin_predict import (PangolinPredictConfig, PangolinPredictInput,
                                                                      run_pangolin_predict)
from proto_tools.tools.rna_splicing.spliceai.spliceai_predict import (SpliceAIPredictConfig, SpliceAIPredictInput,
                                                                      run_spliceai_predict)
from proto_tools.utils.tool_instance import ToolInstance

M = OWN / "model"
recs = json.load(open(M / "constructs.json"))
seqs = [r["seq"] for r in recs]
TISSUES = ["HEART", "LIVER", "BRAIN", "TESTIS"]
t0 = time.time()
with ToolInstance.persist():
    sai = run_spliceai_predict(SpliceAIPredictInput(sequences=seqs), SpliceAIPredictConfig(device="cpu"))
    print(f"SpliceAI {time.time() - t0:.0f} s", flush=True)
    pan = run_pangolin_predict(PangolinPredictInput(sequences=seqs), PangolinPredictConfig(device="cpu",
                                                                                           tissues=TISSUES))
    print(f"Pangolin {time.time() - t0:.0f} s", flush=True)
assert len(sai.results) == len(recs) == len(pan.results)
arr = {}
for i, (r, sp, pp) in enumerate(zip(recs, sai.results, pan.results)):
    p = np.asarray(sp.probabilities, dtype=np.float32)
    assert p.shape == (len(r["seq"]), 3), (r["id"], p.shape)
    q = np.full((len(r["seq"]), len(TISSUES)), np.nan, dtype=np.float32)
    ps = np.asarray(pp.scores, dtype=np.float32)
    assert list(pp.tissues) == TISSUES and pp.output_start == 5000
    assert ps.shape == (len(r["seq"]) - 10000, len(TISSUES)), (r["id"], ps.shape)
    q[5000:len(r["seq"]) - 5000] = ps
    arr[f"s{i:04d}_acc"] = p[:, 1]
    arr[f"s{i:04d}_don"] = p[:, 2]
    arr[f"s{i:04d}_pang"] = q
np.savez_compressed(M / "scores.npz", **arr)
json.dump([r["id"] for r in recs], open(M / "scores_index.json", "w"))
print("wrote", len(recs), "constructs", flush=True)
