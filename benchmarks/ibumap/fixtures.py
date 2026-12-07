"""Regenerate the six-point test oracles using the two pinned source checkouts."""
import argparse
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("source", type=Path)
parser.add_argument("schedule", choices=["constant", "event"])
args = parser.parse_args()
source = args.source.resolve()
commit = {"constant": "8bbb73bbf50c3ac3bfa2146c1309c116a8dc45c5",
          "event": "b30e0bf80d65b2ba4708b1feba1e7050241afd71"}[args.schedule]
assert subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip() == commit
sys.path[:0] = [str(source / "src"), str(source / "experiments/mechanism/scripts")]
for name in ("IBUMAP_FFT_THREADS", "NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy import sparse
from _engine import direct_field, fft_field, kernel_params, run_external
from ibumap.optimizers.ibumap_optimizer import UMAP_AttrForce_sampling
from ibumap.utils import make_epochs_per_sample, cal_degrees

out = Path(__file__).resolve().parents[2] / "smallvis/tests/testthat/fixtures/ibumap"
out.mkdir(parents=True, exist_ok=True)
epochs = 6
m = 16
initial = np.array([[.2, -.1], [.2, -.1], [.23, -.13], [1.2, .8], [-.4, .3], [-.23, -.7]], np.float32)
head, tail, weights = np.array([(0, 1, .875), (0, 2, .875), (0, 3, .4375), (0, 4, .35),
                                (0, 5, .625), (1, 3, .5), (2, 4, .25)]).T
g = sparse.csr_matrix((weights.astype(np.float32), (head, tail)), shape=(6, 6))
g = (g + g.T).tocsr()
np.savetxt(out / "edges.csv", np.c_[head + 1, tail + 1, weights.astype(np.float32)],
           fmt="%.17g", delimiter=",", header="head,tail,weight", comments="")
params = dict(n_epochs=epochs, learning_rate=1., min_dist=.1, spread=1., repulsion_strength=1.,
              umap_epsilon=.001, random_state=42, negative_sample_rate=m, n_jobs=1)
if args.schedule == "event":
    params["repulsion_schedule"] = "event"
kernel = kernel_params(params)
fft = dict(n_interpolation_points=1, intervals_per_integer=1., min_num_intervals=100, n_boxes_per_dim=1.)
period = make_epochs_per_sample(g.data, epochs)
due = period.copy()
degree = cal_degrees(6, g.indptr, g.data)
rows = []
with TemporaryDirectory() as temp:
    path = Path(temp)
    run_external(g, initial, params, {"mode": "production"}, {"snapshot_steps": list(range(epochs+1))}, path)
    def snapshot(t):
        return np.load(path / f"snapshots/step_{t:04d}.npy")
    for t in range(epochs):
        y = snapshot(t)
        next_y = snapshot(t + 1)
        attr = np.zeros_like(y)
        active = np.add.reduceat((due <= t).astype(int), g.indptr[:-1])
        alpha = 1. - max(0, t-1)/epochs
        UMAP_AttrForce_sampling(attr, y, g.indptr, g.indices, len(y), *kernel[:2], alpha,
                                t, period, due, np.zeros(6, bool), np.empty((0, 2), np.float32),
                                np.zeros(6, np.int64), False, .1)
        direct, _ = direct_field(y, np.arange(6), kernel, cap=4.)
        field = fft_field(y, kernel, fft, cap=4.)
        weight = m * (degree if args.schedule == "constant" else active) / (2 * len(y))
        rows.extend(np.column_stack([np.full(6, t), y, direct, field, attr, active, weight, next_y]))
np.savetxt(out / f"{args.schedule}.csv", rows, delimiter=",", fmt="%.17g", comments="",
           header="epoch,x,y,direct_x,direct_y,fft_x,fft_y,attr_x,attr_y,active,weight,next_x,next_y")
print("a, b =", kernel[:2])
