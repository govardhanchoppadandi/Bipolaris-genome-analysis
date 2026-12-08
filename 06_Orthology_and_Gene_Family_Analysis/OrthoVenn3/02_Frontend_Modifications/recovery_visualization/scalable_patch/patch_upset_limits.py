from pathlib import Path
import hashlib
import difflib

ROOT = Path(__file__).resolve().parent
NAME = "UpsetjsView.67301782.js"

source = ROOT / "original" / NAME
output = ROOT / "modified" / NAME

original = source.read_text()
text = original

changes = [
    (
        'height:Math.min(h*.65,500)',
        'height:Math.max(500,_.length*22+220)'
    ),
    (
        'value:1e4,label:"All"',
        'value:Number.MAX_SAFE_INTEGER,label:"All"'
    ),
    (
        'U(M,{value:30,label:"30"})',
        'U(M,{value:30,label:"30"}),'
        'U(M,{value:50,label:"50"}),'
        'U(M,{value:100,label:"100"}),'
        'U(M,{value:200,label:"200"}),'
        'U(M,{value:500,label:"500"})'
    ),
    (
        'O=N.length*10*.65',
        'O=(N||"").length*10*.65'
    ),
    (
        'B=(h-200-O)/b.length',
        'B=(h-200-O)/Math.max(1,b.length)'
    )
]

for old, new in changes:
    count = text.count(old)

    if count != 1:
        raise RuntimeError(
            f"Expected exactly one match, found {count}: {old}"
        )

    text = text.replace(old, new, 1)
    print("PATCHED:", old, "->", new)

output.write_text(text)

diff = "\n".join(difflib.unified_diff(
    original.splitlines(),
    text.splitlines(),
    fromfile="original/" + NAME,
    tofile="modified/" + NAME,
    lineterm=""
))

(ROOT / "upset_limits.patch").write_text(diff + "\n")

print("\nOriginal SHA256:",
      hashlib.sha256(source.read_bytes()).hexdigest())

print("Modified SHA256:",
      hashlib.sha256(output.read_bytes()).hexdigest())

print("\nUPSET LIMIT PATCH CREATED SUCCESSFULLY")
