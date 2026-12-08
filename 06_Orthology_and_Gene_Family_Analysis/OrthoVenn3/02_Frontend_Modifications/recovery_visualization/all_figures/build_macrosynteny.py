from pathlib import Path
import hashlib
import difflib

root = Path("recovery_visualization")
name = "MultiCollinearView.2373c3ea.js"

original = root / "source_backup/static" / name
output = root / "all_figures/modified" / name

before = original.read_text()
s = before

def replace(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new, 1)

# Select all chromosomes and scaffolds.
replace(
    "return t.slice(0,Math.min(6,t.length))",
    "return t"
)

# Correct invalid NaN comparison.
replace(
    'Number(n[0].label.split("|")[1])!==NaN',
    'Number.isFinite(Number(n[0].label.split("|")[1]))'
)

# Rebuild complete layout after loading adjacent pairs.
replace(
    "W.value=!1,l&&Q()",
    "W.value=!1,Q()"
)

output.write_text(s)

patch = root / "all_figures" / (name + ".patch")

patch.write_text("".join(difflib.unified_diff(
    before.splitlines(keepends=True),
    s.splitlines(keepends=True),
    fromfile="original/" + name,
    tofile="modified/" + name
)))

print("BUILT:", name)
print("Chromosome selection: ALL")
print("Genome selection: Dynamic")
print("SHA256:", hashlib.sha256(
    output.read_bytes()
).hexdigest())

print("MACROSYNTENY PATCH BUILD SUCCESSFUL")
