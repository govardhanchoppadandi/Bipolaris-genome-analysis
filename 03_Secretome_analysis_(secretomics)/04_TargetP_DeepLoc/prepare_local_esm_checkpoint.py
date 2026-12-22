#!/usr/bin/env python3

import argparse
from pathlib import Path

import torch


def main():

    parser = argparse.ArgumentParser(
        description="Optional local ESM1b checkpoint reconstruction"
    )

    parser.add_argument(
        "--source",
        type=Path,
        default=(
            Path.home() /
            "software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0"
        )
    )

    parser.add_argument(
        "--cache-root",
        type=Path,
        default=(
            Path.home() / "deeploc_esm_from_deeptmhmm"
        )
    )

    options = parser.parse_args()

    source = options.source

    cache = options.cache_root / "hub/checkpoints"

    cache.mkdir(parents=True, exist_ok=True)

    model_file = cache / "esm1b_t33_650M_UR50S.pt"

    regression_file = (
        cache /
        "esm1b_t33_650M_UR50S-contact-regression.pt"
    )

    if model_file.exists() or regression_file.exists():

        raise SystemExit(
            "Checkpoint files already exist. "
            "No existing files will be overwritten."
        )

    args = torch.load(
        source / "esm_model_args.pt",
        map_location="cpu"
    )

    if (
        args.arch != "roberta_large"
        or args.layers != 33
        or args.embed_dim != 1280
        or args.attention_heads != 20
    ):

        raise RuntimeError("Unexpected ESM model architecture.")

    state = torch.load(
        source / "esm_model_state_dict.pt",
        map_location="cpu"
    )

    regression = {
        key: value
        for key, value in state.items()
        if key.startswith("contact_head.regression.")
    }

    expected = {
        "contact_head.regression.weight",
        "contact_head.regression.bias"
    }

    if set(regression) != expected:

        raise RuntimeError(
            "Contact regression weights missing or unexpected."
        )

    torch.save(
        {"args": args, "model": state},
        model_file
    )

    torch.save(
        {"model": regression},
        regression_file
    )

    print("LOCAL CHECKPOINT CREATED")
    print("Model:", model_file)
    print("Regression:", regression_file)
    print("Set TORCH_HOME to:", options.cache_root)
    print(
        "Exact equivalence to the official checkpoint "
        "has not been established."
    )


if __name__ == "__main__":

    main()
