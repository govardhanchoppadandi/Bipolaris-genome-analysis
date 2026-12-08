#!/usr/bin/env python3

"""
Apply the documented OrthoVenn3 frontend changes.

Run against local copies of the original files.
Does not restart Docker or modify running containers.
"""

import argparse
from pathlib import Path

parser = argparse.ArgumentParser()

parser.add_argument("--javascript", required=True)
parser.add_argument("--nginx", required=True)
parser.add_argument("--output", required=True)

args = parser.parse_args()

output = Path(args.output)
output.mkdir(parents=True, exist_ok=True)

js = Path(args.javascript).read_text()

old = (
    'h.size>50&&(o=!1,f=`The file has '
    '${h.size} chromosome types, limit is 50`)'
)

new = (
    'h.size>1000&&(o=!1,f=`The file has '
    '${h.size} chromosome types, limit is 1000`)'
)

if js.count(old) != 1:
    raise RuntimeError(
        "Expected original JavaScript expression not found."
    )

js = js.replace(old, new, 1)

(output / Path(args.javascript).name).write_text(js)

nginx = Path(args.nginx).read_text()

old_proxy = "http://localhost:8102"
new_proxy = "http://orthovenn3-api:8102"

if old_proxy not in nginx:
    raise RuntimeError("Original proxy destination not found.")

nginx = nginx.replace(old_proxy, new_proxy)

(output / Path(args.nginx).name).write_text(nginx)

print("Frontend modifications generated successfully.")
