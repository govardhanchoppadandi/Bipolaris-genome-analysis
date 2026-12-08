from pathlib import Path
import quickjs
import json
import time

root = Path(__file__).resolve().parent

source = (
    root / "modified/UpsetjsView.generalized.js"
).read_text()

start = source.index("S=async()=>{")
end = source.index(";er(()=>{S()})", start)

function = source[start:end].replace(
    "S=async()=>", "S=()=>", 1
)

ctx = quickjs.Context()

ctx.eval("""
var t={};
var r={value:{}};
var l={value:[]};
var s={value:null};

var ur=names=>name=>"#336699";
var fr=colours=>"#336699";
var k=()=>{};

var f=({overlaps})=>overlaps.map(h=>({
    name:h.name,
    sets:h.species,
    value:h.clusterCount,
    clusters:h.clusterCount,
    proteins:h.itemCount,
    overlaps:h.species.length
}));

var Q=(type,name,sets,elems,colour)=>({
    type:type,
    name:name,
    sets:sets,
    elems:elems,
    color:colour(Array.from(sets).map(x=>x.color)),
    cardinality:elems.length,
    degree:sets.size
});

var S;
""")

ctx.eval(function)

for n in [6, 29, 50, 100, 200, 500]:

    names = [f"Genome_{i+1:03d}" for i in range(n)]

    overlaps = [{
        "name": "Core",
        "species": names,
        "clusterCount": 6386,
        "itemCount": 6386*n
    }]

    for i, name in enumerate(names):
        overlaps.append({
            "name": name,
            "species": [name],
            "clusterCount": i+1,
            "itemCount": (i+1)*2
        })

    species = [{
        "name": name,
        "clusterCount": 6386+i+1
    } for i, name in enumerate(names)]

    data = {
        "species": species,
        "overlaps": overlaps
    }

    settings = {
        "species": names,
        "minIntersectCount": 1,
        "orderType": "desc",
        "orderBy": "cardinality",
        "topCount": 9007199254740991
    }

    ctx.eval("t.vennData="+json.dumps(data))
    ctx.eval("r.value="+json.dumps(settings))

    started = time.perf_counter()

    ctx.eval("S()")

    result = json.loads(ctx.eval("""
        JSON.stringify({
            species:s.value.sets.length,
            intersections:s.value.combinations.length,
            clusters:s.value.combinations.reduce(
                (a,b)=>a+b.cardinality,0
            ),
            proteins:s.value.combinations.reduce(
                (a,b)=>a+b.proteins,0
            ),
            coreDegree:s.value.combinations[0].degree
        })
    """))

    elapsed = time.perf_counter()-started

    assert result["species"] == n
    assert result["intersections"] == n+1
    assert result["clusters"] == sum(
        x["clusterCount"] for x in overlaps
    )
    assert result["proteins"] == sum(
        x["itemCount"] for x in overlaps
    )
    assert result["coreDegree"] == n

    print(
        f"PASS | Genomes={n:3d} | "
        f"Intersections={n+1:4d} | "
        f"Time={elapsed:.4f}s"
    )

    # Minimum intersection degree test
    ctx.eval("r.value.minIntersectCount=2; S()")
    assert ctx.eval(
        "s.value.combinations.length"
    ) == 1

    # Species deselection test
    ctx.eval("""
        r.value.minIntersectCount=1;
        r.value.species=r.value.species.slice(1);
        S()
    """)

    assert ctx.eval(
        "s.value.sets.length"
    ) == n-1

    assert ctx.eval(
        "s.value.combinations.length"
    ) == n-1

    print("       Filtering: PASS")

print("\nALL SPARSE UPSET LOGIC TESTS SUCCESSFUL")
