#!/usr/bin/env python3
"""Apply our tested local optimization to a licensed DeepTMHMM installation.
No vendor source or model weights are distributed in this repository.
"""
import argparse
from pathlib import Path
import re

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--model-dir", type=Path, default=Path.home() / "software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0")
args = parser.parse_args()
root = args.model_dir
predict = (root / "predict.py").read_text()
utils = (root / "utils.py").read_text()

def replace_once(text, anchor, new):
    if text.count(anchor) != 1:
        raise RuntimeError(f"Expected exactly one source anchor: {anchor!r}. Inspect licensed source before proceeding.")
    return text.replace(anchor, new, 1)

predict = replace_once(predict, "from utils import", "from utils_optimized import")

# Reuse the same per-sequence ESM embedding across the five ensemble models.
cache_code = '''
import hashlib
import types

_batch_embedding_cache = {}

def _shared_get_esm_embeddings(self, original_aa_string):
    embeddings_list = []
    max_length = 0

    for aa_string in original_aa_string:
        key = hashlib.md5(aa_string.encode()).hexdigest()
        if key not in _batch_embedding_cache:
            _batch_embedding_cache[key] = torch.load(
                os.path.join(self.esm_embeddings_dir, key),
                map_location="cpu"
            )
        embedding = _batch_embedding_cache[key]
        embeddings_list.append(embedding)
        max_length = max(max_length, embedding.size(0))

    masked_embeddings_list = []
    for embedding in embeddings_list:
        sequence_len = embedding.size(0)
        if sequence_len < max_length:
            padding = torch.zeros(
                max_length - sequence_len,
                1280,
                dtype=embedding.dtype
            )
            masked_embeddings_list.append(torch.cat((embedding, padding)))
        else:
            masked_embeddings_list.append(embedding)

    return torch.stack(masked_embeddings_list).transpose(0, 1)

'''
anchor = "torch.set_num_threads(os.cpu_count())"
# In the Bipolaris adaptation the original thread settings were retained.
predict = replace_once(predict, anchor, cache_code + anchor)
predict, count = re.subn(r"(?m)^chunk_size\s*=\s*1\s*$", "chunk_size = 4", predict)
if count != 1:
    raise RuntimeError("Could not identify topology batch size")
anchor = "    model.eval()"
predict = replace_once(predict, anchor, anchor + "\n    model.get_esm_embeddings = types.MethodType(_shared_get_esm_embeddings, model)")
anchor = "for sequence_chunk in protein_sequence_chunks:"
predict = replace_once(predict, anchor, anchor + "\n        _batch_embedding_cache.clear()")
predict = predict.replace("'seaborn-whitegrid'", "'seaborn-v0_8-whitegrid'")

# Cache reuse within the current output directory (as in the tested adaptation).
anchor = "for idx, seq in enumerate(tqdm(sequences"
lines = utils.splitlines(keepends=True)
matches = [i for i, line in enumerate(lines) if anchor in line]
if len(matches) != 1:
    raise RuntimeError("Embedding loop not identified")
i = matches[0]
indent = re.match(r"\s*", lines[i]).group() + "    "
lines.insert(i + 1,
    indent + 'embedding_path = os.path.join(esm_embeddings_dir, hash_aa_string(seq))\n'
    + indent + 'if os.path.isfile(embedding_path) and os.path.getsize(embedding_path) > 0:\n'
    + indent + '    continue\n')
utils = "".join(lines)

outputs = {"predict_optimized.py": predict, "utils_optimized.py": utils}
for name, content in outputs.items():
    compile(content, name, "exec")
    if (root / name).exists():
        raise SystemExit(f"ERROR: {root / name} already exists. Do not overwrite a tested predictor.")
for name, content in outputs.items():
    (root / name).write_text(content)
    print("Created:", root / name)
print("Original files preserved. Benchmark both predictors before production.")
