#!/usr/bin/env python

import os
import hashlib
import importlib
import importlib.metadata
from pathlib import Path

import torch
import numpy as np
from tqdm import tqdm

torch.set_num_threads(4)

dl = importlib.import_module("DeepLoc2.deeploc2")

original_forward = dl.ESM1bE2E.forward
original_run = dl.run_model_esm1b

CACHE = None

stats = {"cached": 0, "predicted": 0}


def cache_directory(args):

    package = Path(dl.__file__).parent

    model_dir = Path(torch.hub.get_dir()) / "checkpoints"

    files = [
        model_dir / "esm1b_t33_650M_UR50S.pt",
        model_dir / "esm1b_t33_650M_UR50S-contact-regression.pt",
        package / "models/ESM1b_alphabet.pkl"
    ]

    files += sorted(package.glob("*.py"))

    files += sorted(
        (package / "models/models_esm1b").rglob("*.ckpt")
    )

    digest = hashlib.sha256()

    digest.update(b"deeploc-single-protein-cache-v1")

    for value in [
        torch.__version__,
        np.__version__,
        importlib.metadata.version("fair-esm"),
        importlib.metadata.version("pytorch-lightning"),
        str(torch.get_num_threads()),
        str(args.device)
    ]:
        digest.update(str(value).encode())

    print("Checking local model fingerprint...", flush=True)

    for file in files:

        if not file.is_file():
            raise FileNotFoundError(file)

        digest.update(str(file).encode())

        with file.open("rb") as handle:
            for block in iter(lambda: handle.read(1048576), b""):
                digest.update(block)

    directory = (
        Path.home()
        / "deeploc_prediction_cache"
        / digest.hexdigest()
    )

    directory.mkdir(parents=True, exist_ok=True)

    return directory


def cached_forward(self, toks, lens, non_mask):

    if toks.shape[0] != 1:
        raise RuntimeError("Expected single-protein prediction")

    digest = hashlib.sha256()

    for tensor in (toks, lens, non_mask):

        array = tensor.detach().cpu().contiguous().numpy()

        digest.update(str(array.shape).encode())
        digest.update(str(array.dtype).encode())
        digest.update(array.tobytes())

    key = digest.hexdigest()

    path = CACHE / (key + ".npz")

    if path.is_file():

        try:

            with np.load(path, allow_pickle=False) as data:

                result = tuple(
                    data[name]
                    for name in ("ml", "attn", "st", "mt")
                )

            stats["cached"] += 1

            return result

        except Exception:

            print("Invalid cache entry. Recomputing.", flush=True)

    result = original_forward(self, toks, lens, non_mask)

    temp = CACHE / (key + f".tmp.{os.getpid()}")

    with temp.open("wb") as handle:

        np.savez(
            handle,
            ml=result[0],
            attn=result[1],
            st=result[2],
            mt=result[3]
        )

    os.replace(temp, path)

    stats["predicted"] += 1

    return result


def run_with_progress(embed_dataloader, args, test_df):

    global CACHE

    CACHE = cache_directory(args)

    stats["cached"] = 0
    stats["predicted"] = 0

    print("DeepLoc CPU threads:", torch.get_num_threads())
    print("Prediction cache:", CACHE)
    print("Input proteins:", len(test_df))
    print("Loading DeepLoc models...", flush=True)

    progress = tqdm(
        embed_dataloader,
        total=len(embed_dataloader),
        desc="DeepLoc prediction",
        unit="protein",
        dynamic_ncols=True
    )

    try:

        result = original_run(progress, args, test_df)

    finally:

        progress.close()

        print("Reused cached predictions:", stats["cached"])
        print("New predictions:", stats["predicted"], flush=True)

    return result


dl.ESM1bE2E.forward = cached_forward
dl.run_model_esm1b = run_with_progress

raise SystemExit(dl.predict())

