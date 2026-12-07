"""Full fixed-input MNIST run. Invoke through run.sh to set dependencies and threads."""
import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.lines import Line2D
from scipy import sparse
from scipy.linalg import orthogonal_procrustes
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits

N, K = 70_000, 15
HERE = Path(__file__).resolve().parent
PANELS = {"umap_learn": "umap-learn", "ibumap_production": "Authors’ ibUMAP",
          "smallvis_constant": "smallvis ibUMAP"}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_inputs(upstream):
    mech = upstream / "experiments/mechanism"
    data = upstream / "datasets/processed/mnist784"
    fixed = mech / "results/01_fixed_inputs/mnist784/neighbors_15"
    meta = json.loads((fixed / "metadata.json").read_text())
    x = np.load(data / "features.npy", mmap_mode="r")
    assert x.shape == (N, 784) and x.dtype == np.float32 and x.min() == 0 and x.max() == 1
    obs = pd.read_csv(data / "obs.csv.gz", usecols=["sample_id", "split", "label"])
    assert np.array_equal(obs.sample_id, np.arange(N))
    assert (obs.split[:60000] == "train").all() and (obs.split[60000:] == "test").all()
    cfg = yaml.safe_load((mech / "configs/experiment.yaml").read_text())
    assert meta["params"] == cfg["fixed_inputs"]
    hashes = {name: sha(fixed / name) for name in ["optimizer_graph_csr.npz", "init_embedding.npy"]}
    assert all(meta["hashes"][name] == digest for name, digest in hashes.items())
    hashes["features.npy"] = sha(data / "features.npy")
    reference = (upstream / "datasets/reference/mnist784/checksums.txt").read_text().splitlines()
    feature_hash = next(line.split()[0] for line in reference if line.endswith("  features.npy"))
    assert meta["feature_sha256"] == hashes["features.npy"] == feature_hash
    graph = sparse.load_npz(fixed / "optimizer_graph_csr.npz")
    init = np.load(fixed / "init_embedding.npy")
    assert graph.shape == (N, N) and graph.has_canonical_format and (graph != graph.T).nnz == 0
    assert graph.dtype == init.dtype == np.float32 and init.shape == (N, 2)
    return x, obs.label.to_numpy(), graph, init, cfg, hashes, meta


def r_layout(cache, out, graph, init, schedule, a, b, backend):
    with TemporaryDirectory(dir=cache) as tmp:
        tmp = Path(tmp)
        for name, array, dtype in [("p", graph.indptr, "<i4"), ("indices", graph.indices, "<i4"),
                                   ("weight", graph.data, "<f4"), ("init", init.T, "<f4")]:
            array.astype(dtype, copy=False).tofile(tmp / name)
        subprocess.run(["Rscript", "--vanilla", HERE / "layout.R", cache, tmp, schedule,
                        repr(a), repr(b), backend], check=True)
        y = np.fromfile(tmp / "result", dtype="<f8").reshape((N, 2), order="F")
        shutil.copyfile(tmp / "R-session.txt", out / f"R-session-{schedule}.txt")
        return y, float((tmp / "seconds").read_text())


def embedding_neighbors(y):
    _, neighbors = cKDTree(y).query(y, k=K + 1)
    # A point in a tied group need not be the first returned index.
    keep = neighbors != np.arange(len(y))[:, None]
    return neighbors[keep & (np.cumsum(keep, axis=1) <= K)].reshape(-1, K)


def overlap(left, right):
    hits = (left[:, :, None] == right[:, None, :]).any(axis=2)
    return float(hits.mean())


def input_neighbors(x, cache, digest):
    # Exhaustive Euclidean search; query at most 256 rows against the full set.
    # sklearn's X=None training-query shortcut would obscure the memory bound.
    path = cache / f"exact-euclidean-{K}-{digest}.npy"
    if not path.exists():
        features = np.asarray(x, dtype=np.float64, order="C")
        index = NearestNeighbors(algorithm="brute", metric="euclidean", n_jobs=1).fit(features)
        result = np.empty((N, K), np.int32)
        with threadpool_limits(limits=6, user_api="blas"):
            for start in range(0, N, 256):
                stop = min(start + 256, N)
                idx = index.kneighbors(features[start:stop], n_neighbors=K+1, return_distance=False)
                keep = idx != np.arange(start, stop)[:, None]
                result[start:stop] = idx[keep & (np.cumsum(keep, axis=1) <= K)].reshape(-1, K)
        temp = path.with_suffix(".tmp.npy")
        np.save(temp, result)
        temp.replace(path)
    return np.load(path, mmap_mode="r")


def pair_distances(x, pairs):
    distances = np.empty(len(pairs))
    for start in range(0, len(pairs), 512):
        q = pairs[start:start+512]
        delta = x[q[:, 0]].astype(np.float64) - x[q[:, 1]]
        distances[start:start+len(q)] = np.linalg.norm(delta, axis=1)
    return distances


def figure(layouts, labels, out):
    display = []
    for name in PANELS:
        y = layouts[name].astype(np.float64)
        y -= y.mean(axis=0)
        if display:
            rotation, _ = orthogonal_procrustes(y, display[-1])
            y = y @ rotation
        display.append(y)
    limit = max(np.abs(y).max() for y in display) * 1.035
    order = np.random.default_rng(42).permutation(N)
    palette = plt.get_cmap("tab10").colors
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.5), sharex=True, sharey=True)
    for ax, title, y in zip(axes, PANELS.values(), display):
        ax.scatter(*y[order].T, s=1.1, c=np.asarray(palette)[labels[order]], alpha=.75,
                   edgecolors="none", rasterized=True)
        ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal")
        ax.set_title(title, fontsize=16)
        ax.tick_params(labelsize=9)
        for spine in ax.spines.values():
            spine.set_color("#b0b0b0")
    fig.suptitle("MNIST  ·  70,000 images  ·  one graph and spectral start", fontsize=19)
    markers = [Line2D([], [], linestyle="none", marker="o", color=c, label=str(i))
               for i, c in enumerate(palette)]
    fig.legend(handles=markers, loc="lower center", ncol=10, frameon=False, title="Digit")
    fig.subplots_adjust(left=.04, right=.99, top=.85, bottom=.16, wspace=.08)
    fig.savefig(out / "mnist.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--event", action="store_true")
    parser.add_argument("--zufft", action="store_true", help="Use the specialized smallvis p=1 FFT")
    args = parser.parse_args()
    cache = args.cache
    upstream = cache / "upstream"
    sys.path.insert(0, str(upstream / "experiments/mechanism/scripts"))
    from _engine import run_external, find_ab_params

    x, labels, graph, init, cfg, hashes, meta = read_inputs(upstream)
    out = cache / "results"
    backend = "zufft" if args.zufft else "stats"
    if args.zufft:
        out = out / "zufft"
    out.mkdir(parents=True, exist_ok=True)
    params = dict(cfg["common_params"], random_state=42, n_epochs=200, verbose=False)
    a, b = find_ab_params(params["spread"], params["min_dist"])
    schedule = "event" if args.event else "constant"
    timings, layouts = {}, {}
    if not args.event:
        for name, mode in [("umap_learn", "reference"), ("ibumap_production", "production")]:
            # Warm each actual entry point on a tiny pruned graph before timing.
            toy = sparse.csr_matrix(np.ones((6, 6), np.float32) - np.eye(6, dtype=np.float32))
            run_external(toy, init[:6], dict(params, n_epochs=3), {"mode": mode},
                         {"snapshot_steps": []}, out)
            start = perf_counter()
            y, _ = run_external(graph, init, params, {"mode": mode}, {"snapshot_steps": []}, out)
            timings[name] = perf_counter() - start
            layouts[name] = y
            np.save(out / f"{name}.npy", y)
            print(f"{name} layout: {timings[name]:.3f} seconds", flush=True)
    name = f"smallvis_{schedule}"
    layouts[name], timings[name] = r_layout(cache, out, graph, init, schedule, a, b, backend)
    np.save(out / f"{name}.npy", layouts[name])
    print(f"{name} layout: {timings[name]:.3f} seconds", flush=True)

    evaluation_start = perf_counter()
    neighbors = input_neighbors(x, cache, hashes["features.npy"])
    rng = np.random.default_rng(42)
    i = rng.integers(N, size=100000)
    j = rng.integers(N - 1, size=len(i))
    pairs = np.column_stack([i, j + (j >= i)])
    np.save(out / "pairs.npy", pairs)
    distances = pair_distances(x, pairs)
    knn = {key: embedding_neighbors(y) for key, y in layouts.items()}
    metrics = []
    for key, y in layouts.items():
        metrics.append(dict(method=key, layout_seconds=timings[key], layout_threads=1,
                            input_overlap_15=overlap(neighbors, knn[key]),
                            pair_spearman=spearmanr(distances, pair_distances(y, pairs)).statistic))
    report = dict(n=N, graph_entries=graph.nnz, seed=42, suite="50k_100k", hashes=hashes,
                  parameters=params, a=a, b=b, schedule=schedule, smallvis_fft_backend=backend,
                  upstream_commit=meta["environment"]["git_commit"],
                  fixed_input_settings=meta["params"], preparation=meta["preparation"]["timings"],
                  python=platform.python_version(),
                  versions={p: version(p) for p in ("ibumap", "umap-learn", "numpy", "scipy",
                                                      "scikit-learn", "pyfftw", "numba", "pynndescent")},
                  input_reference="exact Euclidean, all 70000 queries, self excluded",
                  metrics=metrics)
    if not args.event:
        report["upstream_port_overlap_15"] = overlap(knn["ibumap_production"], knn["smallvis_constant"])
    report["evaluation_seconds"] = perf_counter() - evaluation_start
    filename = "event" if args.event else "comparison"
    (out / f"{filename}.json").write_text(json.dumps(report, indent=2) + "\n")
    pd.DataFrame(metrics).to_csv(out / f"{filename}.csv", index=False)
    if not args.event:
        figure(layouts, labels, out)
    print(pd.DataFrame(metrics).to_string(index=False))


if __name__ == "__main__":
    main()
