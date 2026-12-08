from pathlib import Path
import hashlib

ROOT = Path(__file__).resolve().parent
NAME = "UpsetjsView.67301782.js"

source = ROOT / "modified" / NAME
target = ROOT / "modified" / "UpsetjsView.sparse.js"

s = source.read_text()

start_marker = "var O=Ln(N,"
end_marker = "const I=r.value.orderType"

assert s.count(start_marker) == 1
assert s.count(end_marker) == 1

start = s.index(start_marker)
end = s.index(end_marker, start)

replacement = '''
const selectedSets = new Map(
    N.map(set => [set.name, set])
);

var O = l.value
    .filter(overlap =>
        overlap.sets.length >= r.value.minIntersectCount &&
        overlap.sets.every(name => selectedSets.has(name))
    )
    .map(overlap => {
        const members = overlap.sets.map(
            name => selectedSets.get(name)
        );

        const name = members.length === 1
            ? members[0].name
            : "(" + members.map(x => x.name).join(" ∩ ") + ")";

        const combination = Q(
            "distinctIntersection",
            name,
            new Set(members),
            [overlap],
            fr
        );

        return {
            ...combination,
            cardinality: overlap.clusters,
            clusters: overlap.clusters,
            proteins: overlap.proteins,
            degree: members.length,
            color: fr(members.map(x => x.color))
        };
    });

'''

s = s[:start] + replacement + s[end:]

old = 'if(r.value.orderBy==="proteins")return(T.proteins-z.proteins)*I'

new = old + ';if(r.value.orderBy==="degree")return(T.degree-z.degree)*I'

assert s.count(old) == 1
s = s.replace(old, new, 1)

old = 'function w(_){var b=Array.from(_.sets.values())'
new = 'function w(_){if(!_||!_.sets)return;var b=Array.from(_.sets.values())'

assert s.count(old) == 1
s = s.replace(old, new, 1)

old = 't.onOverlapClick&&t.onOverlapClick(N)'
new = 'N&&t.onOverlapClick&&t.onOverlapClick(N)'

assert s.count(old) == 1
s = s.replace(old, new, 1)

target.write_text(s)

print("Recursive intersection generation bypassed")
print("Observed intersections only")
print("Dynamic species count retained")
print("Cluster and protein counts retained")
print("Degree sorting enabled")
print("Output:", target)
print("SHA256:", hashlib.sha256(target.read_bytes()).hexdigest())
print("SPARSE UPSET PATCH CREATED")
