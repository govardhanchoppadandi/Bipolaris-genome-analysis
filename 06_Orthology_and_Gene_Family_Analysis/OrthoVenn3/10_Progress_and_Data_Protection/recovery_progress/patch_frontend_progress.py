from pathlib import Path

BASE = Path("recovery_progress")

source = BASE / "source_backup/Result.424a5b26.js.original"
output = BASE / "Result.424a5b26.js.patched"

text = source.read_text(encoding="utf-8")

def replace_once(old, new):
    global text
    count = text.count(old)
    assert count == 1, (old, count)
    text = text.replace(old, new, 1)

# Read actual progress from the published JSON.
replace_once(
    'var u=v.findIndex(c=>c.name===I);e.value=',
    '''
    let realProgress=null;
    if(T.params.taskId==="50c893c4c1534328b9d5ae20c16bf832"){
        try{
            const response=await fetch(
                "/__data/result/"+T.params.taskId+"/real_progress.json",
                {cache:"no-store"}
            );
            if(response.ok){
                const data=await response.json();
                if(data.task_id===T.params.taskId){
                    realProgress=data;
                }
            }
        }catch(error){
            console.warn("Real progress unavailable",error);
        }
    }
    var u=v.findIndex(c=>c.name===I);e.value=
    '''
)

replace_once(
    'status_percent:Number(R),task_name:A',
    'status_percent:Number(R),realProgress:realProgress,task_name:A'
)

# Prevent premature results-page redirection for this task.
replace_once(
    '(e.value.task_status==="Done"||Number(e.value.status_percent)===100)',
    '''(
        T.params.taskId==="50c893c4c1534328b9d5ae20c16bf832"
        ? (
            e.value.task_status==="Done" &&
            e.value.realProgress?.all_validated===true
          )
        : (
            e.value.task_status==="Done" ||
            Number(e.value.status_percent)===100
          )
    )'''
)

# Display measured milestone progress.
replace_once(
    'l=()=>Number(e.value.status_percent)',
    '''l=()=>(
        T.params.taskId==="50c893c4c1534328b9d5ae20c16bf832"
        ? (e.value.realProgress?.overall_percent ?? 0)
        : Number(e.value.status_percent)
    )'''
)

# Correct individual stage indicators.
replace_once(
    'P=h=>e.value.task_status==="error"?"error":',
    '''P=h=>T.params.taskId==="50c893c4c1534328b9d5ae20c16bf832"
    ? ({
        "Completed":"finish",
        "In progress":"process",
        "Pending":"wait",
        "Error":"error"
    }[e.value.realProgress?.stages?.[h.name]] || "wait")
    : e.value.task_status==="error"?"error":'''
)

# Correct the label for the percentage.
replace_once(
    'n(x(l()+"%"),1)',
    '''n(x(
        T.params.taskId==="50c893c4c1534328b9d5ae20c16bf832"
        ? (
            e.value.realProgress
            ? l().toFixed(2)+"% (workflow milestones)"
            : "Actual progress unavailable"
          )
        : l()+"%"
    ),1)'''
)

# Add actual computational progress below the overall indicator.
replace_once(
    'a(B,{data:H()',
    '''(
        e.value.realProgress
        ? o("div",{
            style:{
                padding:"15px",
                margin:"12px 0",
                border:"1px solid #dcdfe6",
                borderRadius:"8px"
            }
          },[
            o("strong",null,"Measured computational progress"),
            o("p",null,
                "Workflow milestones: "+
                e.value.realProgress.completed_stages+
                " / "+
                e.value.realProgress.total_stages
            ),
            o("p",null,
                "MCScanX comparisons: "+
                e.value.realProgress.collinearity.completed+
                " / "+
                e.value.realProgress.collinearity.total
            ),
            o("progress",{
                value:e.value.realProgress.collinearity.completed,
                max:e.value.realProgress.collinearity.total,
                style:{width:"100%",height:"20px"}
            }),
            o("p",null,
                "MCScanX progress: "+
                e.value.realProgress.collinearity.percent.toFixed(2)+"%"
            ),
            o("p",null,
                "Cluster relationship: "+
                e.value.realProgress.stages[
                    "Calculating orthologous clusters relationship"
                ]
            ),
            o("hr"),
            o("strong",null,"Stage 8 — Phylogenetic analysis"),
            o("p",null,
                "Current step: "+
                (e.value.realProgress.phylogeny?.stage ?? "Pending")
            ),
            o("p",null,
                "Aligned and trimmed families: "+
                (e.value.realProgress.phylogeny?.completed ?? 0)+
                " / "+
                (e.value.realProgress.phylogeny?.total ?? 5376)
            ),
            o("progress",{
                value:e.value.realProgress.phylogeny?.completed ?? 0,
                max:e.value.realProgress.phylogeny?.total ?? 5376,
                style:{width:"100%",height:"20px"}
            }),
            o("p",null,
                "Alignment progress: "+
                Number(
                    e.value.realProgress.phylogeny?.percent ?? 0
                ).toFixed(2)+"%"
            ),
            o("p",null,
                "FastTree rate category last reported: "+
                (e.value.realProgress.phylogeny?.rate_current ?? 0)+
                " / "+
                (e.value.realProgress.phylogeny?.rate_total ?? 20)
            ),
            o("small",null,
                "Rate categories are not total FastTree progress."
            ),
            o("p",null,
                "Latest phylogenetic log: "+
                (e.value.realProgress.phylogeny?.latest_log ?? "")
            ),
            o("hr"),
            o("strong",null,"Stage 9 and 10 — Automatic continuation"),
            o("p",null,
                "Expansion and contraction: "+
                e.value.realProgress.stages[
                    "Computing expansion and contraction of othologous clusters"
                ]
            ),
            o("p",null,
                "Finalization: "+
                e.value.realProgress.stages["Done"]
            ),
            o("p",null,
                e.value.realProgress.automatic_pipeline?.message ??
                "Waiting for validated phylogeny"
            ),
            o("p",null,
                "Last data update: "+
                new Date(
                    e.value.realProgress.updated_utc
                ).toLocaleString()
            ),
            o("small",null,
                "Overall percentage measures completed milestones, not total computational time."
            )
          ])
        : F("",!0)
    ),a(B,{data:H()'''
)

output.write_text(text, encoding="utf-8")

print("ALL FRONTEND REPLACEMENTS SUCCESSFUL")
print("Original bytes:", source.stat().st_size)
print("Patched bytes:", output.stat().st_size)
print("Output:", output)
