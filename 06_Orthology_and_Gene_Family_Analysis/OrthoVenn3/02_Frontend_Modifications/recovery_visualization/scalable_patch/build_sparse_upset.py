from pathlib import Path
import hashlib
import difflib

root = Path(__file__).resolve().parent

original = root / "original/UpsetjsView.67301782.js"
output = root / "modified/UpsetjsView.generalized.js"

source = original.read_text()
s = source

def replace_once(old, new):
    global s
    assert s.count(old) == 1, (
        "Expected exactly one match: " + old[:100]
    )
    s = s.replace(old, new, 1)

# Replace recursive intersection enumeration.
start = s.index("S=async()=>{l.value=f(t.vennData);")
end = s.index(";er(()=>{S()})", start)

replacement = """S=async()=>{
    l.value=f(t.vennData);

    const selected=new Set(r.value.species);
    const colours=ur(
        t.vennData.species.map(sp=>sp.name)
    );

    const metadata=new Map(
        t.vennData.species.map(sp=>[sp.name,sp])
    );

    const members=new Map(
        t.vennData.species.map(sp=>[sp.name,[]])
    );

    for(const overlap of l.value){
        for(const name of overlap.sets){
            if(members.has(name)){
                members.get(name).push(overlap);
            }
        }
    }

    const N=t.vennData.species
        .filter(sp=>selected.has(sp.name))
        .map(sp=>({
            type:"set",
            name:sp.name,
            elems:members.get(sp.name),
            cardinality:sp.clusterCount||0,
            color:colours(sp.name)
        }));

    const lookup=new Map(
        N.map(sp=>[sp.name,sp])
    );

    let O=[];

    for(const overlap of l.value){

        if(overlap.sets.length<
            r.value.minIntersectCount)continue;

        if(!overlap.sets.every(
            name=>lookup.has(name)
        ))continue;

        const sets=new Set(
            overlap.sets.map(name=>lookup.get(name))
        );

        const names=Array.from(sets)
            .map(sp=>sp.name).sort();

        const name=names.length===1
            ?names[0]
            :"("+names.join(" ∩ ")+")";

        const combination=Q(
            "distinctIntersection",
            name,
            sets,
            [overlap],
            fr
        );

        combination.cardinality=overlap.clusters;
        combination.clusters=overlap.clusters;
        combination.proteins=overlap.proteins;
        combination.overlapName=overlap.name;

        O.push(combination);
    }

    const direction=
        r.value.orderType==="asc"?1:-1;

    const field=r.value.orderBy==="proteins"
        ?"proteins"
        :r.value.orderBy==="degree"
        ?"degree"
        :"cardinality";

    O.sort((a,b)=>
        direction*(a[field]-b[field])
        ||a.name.localeCompare(b.name)
    );

    O=O.slice(0,r.value.topCount);

    s.value={sets:N,combinations:O};

    k();
}"""

s = s[:start] + replacement + s[end:]

# Replace original click handler.
start = s.index("function w(_){var b=Array.from")
end = s.index("function k(){", start)

s = s[:start] + """function w(combination){
    if(!combination||!combination.sets)return;

    const names=Array.from(combination.sets)
        .map(sp=>sp.name).sort();

    const overlap=t.vennData.overlaps.find(
        item=>item.species.length===names.length
        &&[...item.species].sort().every(
            (name,index)=>name===names[index]
        )
    );

    if(overlap&&t.onOverlapClick){
        t.onOverlapClick(overlap);
    }
}""" + s[end:]

# Dynamic height, without the original 500px ceiling.
replace_once(
    "height:Math.min(h*.65,500)",
    "height:Math.max(400,220+_.length*22)"
)

# Handle empty species selections.
replace_once(
    "O=N.length*10*.65",
    "O=(N||'').length*10*.65"
)

replace_once(
    "B=(h-200-O)/b.length",
    "B=(h-200-O)/Math.max(1,b.length)"
)

# Remove the 10,000-intersection limit from All.
replace_once(
    'U(M,{value:1e4,label:"All"})',
    'U(M,{value:Number.MAX_SAFE_INTEGER,label:"All"})'
)

# Refresh when input data changes.
replace_once(
    "tr(()=>t.vennData,_=>{})",
    "tr(()=>t.vennData,_=>{S()})"
)

output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(s)

patch = root / "generalized_upset.patch"

patch.write_text("".join(difflib.unified_diff(
    source.splitlines(keepends=True),
    s.splitlines(keepends=True),
    fromfile="original/UpsetjsView.67301782.js",
    tofile="modified/UpsetjsView.generalized.js"
)))

print("Original bytes:", original.stat().st_size)
print("Modified bytes:", output.stat().st_size)
print("Original SHA256:",
      hashlib.sha256(original.read_bytes()).hexdigest())
print("Modified SHA256:",
      hashlib.sha256(output.read_bytes()).hexdigest())
print("Output:", output)
print("Patch:", patch)
print("GENERALIZED SPARSE UPSET BUILD SUCCESSFUL")
