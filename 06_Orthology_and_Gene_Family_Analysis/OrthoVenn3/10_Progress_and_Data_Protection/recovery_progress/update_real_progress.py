import json
import re
import os
from pathlib import Path
from datetime import datetime, timezone

BASE = Path("/mnt/d/Bipolaris_genomes/Orthoven3")
TASK = "50c893c4c1534328b9d5ae20c16bf832"

LOGS = BASE / "logs"
RESULT = BASE / "result" / TASK

def read_log(name):
    path = LOGS / name
    return path.read_text(errors="replace") if path.exists() else ""

stage1 = read_log("orthovenn3_recovery_stage1.log")
stage2 = read_log("orthovenn3_recovery_stage2.log")
stage3 = read_log("orthovenn3_recovery_stage3.log")

s1_done = "RECOVERY STAGE 1 SUCCESSFUL" in stage1
s2_done = "PROTEIN NETWORK RECOVERY SUCCESSFUL" in stage2
s3_done = "COLLINEARITY RECOVERY SUCCESSFUL" in stage3

relationship_log = read_log(
    "orthovenn3_recovery_relationship.log"
)

relationship_done = (
    "CLUSTER RELATIONSHIP RECOVERY SUCCESSFUL"
    in relationship_log
)

relationship_status = (
    "Completed" if relationship_done else
    "Error" if "Traceback (most recent call last)"
    in relationship_log else
    "In progress" if relationship_log else "Pending"
)

matches = re.findall(r"Completed:\s*(\d+)/435", stage3)
completed_pairs = min(435, max(map(int, matches), default=0))

def status(done):
    return "Completed" if done else "Pending"

stages = {
    "Prepare fasta and gff file": status(s1_done),
    "Computing orthologous by OrthoMCL algorithm": status(s1_done),
    "Orthologous overlap annotation and clusters GO enrichment": status(s1_done),
    "Cluster statistic": status(s1_done),
    "Calculating orthologous protein interaction network": status(s2_done),
    "Calculating orthologous clusters relationship": relationship_status,
    "Calculating collinearity scores between species": (
        "Completed" if s3_done else
        "Error" if "Traceback (most recent call last)" in stage3 else
        "In progress" if stage3 else "Pending"
    ),
    "Calculating the evolutionary relationship between species": "Pending",
    "Computing expansion and contraction of othologous clusters": "Pending",
    "Done": "Pending"
}


# Integrate actual Stage 8, 9 and 10 recovery progress.

def read_json(name):
    try:
        return json.loads((RESULT / name).read_text())
    except (OSError, ValueError):
        return {}

phy = read_json("phylogeny_progress.json")
phy_summary = read_json("phylogeny_recovery_summary.json")
auto = read_json("automatic_pipeline_progress.json")

phy_log = read_log("orthovenn3_recovery_phylogeny.log")
auto_log = read_log("orthovenn3_automatic_pipeline.log")

phy_done = (
    phy_summary.get("validated") is True
    and phy_summary.get("completed") == 5376
    and phy_summary.get("species") == 29
)

phy_failed = (
    not phy_done
    and "Traceback (most recent call last)" in phy_log
)

auto_failed = "PIPELINE FAILED" in auto_log

auto_completed = auto.get("completed_milestones", 0)

stage9_done = phy_done and auto_completed >= 9

stage10_done = (
    stage9_done
    and auto_completed == 10
    and auto.get("all_validated") is True
    and not auto_failed
)

stages[
    "Calculating the evolutionary relationship between species"
] = (
    "Completed" if phy_done else
    "Error" if phy_failed else
    "In progress" if phy_log else
    "Pending"
)

stages[
    "Computing expansion and contraction of othologous clusters"
] = (
    "Completed" if stage9_done else
    "Error" if auto_failed and phy_done else
    "In progress" if phy_done and auto.get("stage") == 9 else
    "Pending"
)

stages["Done"] = (
    "Completed" if stage10_done else
    "Error" if auto_failed and stage9_done else
    "In progress" if stage9_done else
    "Pending"
)

rate_matches = re.findall(
    r"Site likelihoods with rate category\s+(\d+) of\s+(\d+)",
    phy_log
)

rate_current, rate_total = (
    map(int, rate_matches[-1])
    if rate_matches else (0, 20)
)

phy_details = {
    "stage": phy.get("stage", "Pending"),
    "completed": phy.get("completed", 0),
    "total": phy.get("total", 5376),
    "percent": phy.get("percent", 0),
    "validated": phy_done,
    "rate_current": rate_current,
    "rate_total": rate_total,
    "latest_log": (
        phy_log.strip().splitlines()[-1]
        if phy_log.strip() else ""
    )
}


# CAFE5 LIVE RECOVERY INTEGRATION

import subprocess
import math

cafe_root = RESULT / "cafe5_regularized"

if phy_done and not stage9_done and cafe_root.exists():

    recovery_active = False
    process_check_ok = False

    try:
        processes = subprocess.check_output(
            ["ps", "-eo", "pid,stat,args"],
            text=True,
            timeout=5
        )

        recovery_active = any(
            "/home/conda/bin/python -u "
            "/tmp/run_regularized_cafe5.py" in line
            and "docker exec" not in line
            and not line.split()[1].startswith("Z")
            for line in processes.splitlines()[1:]
            if len(line.split()) >= 3
        )

        process_check_ok = True

    except (OSError, subprocess.SubprocessError):
        pass

    cafe_logs = sorted(
        cafe_root.glob("epsilon_*/cafe5.log"),
        key=lambda p: p.stat().st_mtime
    )

    if cafe_logs:

        current_log = cafe_logs[-1]
        epsilon = current_log.parent.name.replace(
            "epsilon_", ""
        )

        text = current_log.read_text(errors="replace")

        scores = re.findall(
            r"Score\s*\(-lnL\):\s*(\S+)",
            text
        )

        finite = 0
        nonfinite = 0

        for score in scores:
            try:
                if math.isfinite(float(score)):
                    finite += 1
                else:
                    nonfinite += 1
            except ValueError:
                nonfinite += 1

        lambdas = re.findall(
            r"Lambda:\s*(\S+)", text
        )

        latest_lambda = (
            lambdas[-1] if lambdas else "Pending"
        )

        reports = []

        try:
            reports = json.loads(
                (cafe_root / "recovery_summary.json")
                .read_text()
            )
        except (OSError, ValueError):
            pass

        tests_completed = sum(
            r.get("initial_output_validation") is True
            for r in reports
        )

        details = (
            "r8s optimization completed | "
            "29 genomes retained | "
            f"CAFE5 epsilon={epsilon} | "
            f"Tests with outputs: {tests_completed}/3 | "
            f"Lambda: {latest_lambda} | "
            f"Evaluations: {len(scores)} | "
            f"Finite: {finite} | "
            f"Nonfinite: {nonfinite}"
        )

        if scores and finite == 0:
            details += (
                " | WARNING: No finite likelihood "
                "obtained yet"
            )

        stage9_key = (
            "Computing expansion and contraction "
            "of othologous clusters"
        )

        if recovery_active:

            stages[stage9_key] = "In progress"

            message = (
                "STAGE 9: CAFE5 recovery running | "
                + details
            )

        elif not process_check_ok:

            stages[stage9_key] = "Pending"

            message = (
                "STAGE 9: Process status unavailable | "
                + details
            )

        elif tests_completed == 3:

            stages[stage9_key] = "Pending"

            message = (
                "STAGE 9: CAFE5 tests finished; "
                "independent validation and GO "
                "enrichment pending | " + details
            )

        else:

            stages[stage9_key] = "Error"

            message = (
                "STAGE 9: Recovery process not active; "
                "inspect CAFE5 logs | " + details
            )

        auto = dict(auto)

        auto.update({
            "stage": 9,
            "completed_milestones": 8,
            "total_milestones": 10,
            "percent": 80,
            "message": message,
            "all_validated": False,
            "recovery_active": recovery_active,
            "r8s_validated": True,
            "genomes": 29,
            "epsilon": epsilon,
            "lambda": latest_lambda,
            "likelihood_evaluations": len(scores),
            "finite_likelihoods": finite,
            "nonfinite_likelihoods": nonfinite,
            "cafe5_tests_with_outputs": tests_completed,
            "cafe5_tests_total": 3,
            "updated": datetime.now(
                timezone.utc
            ).isoformat()
        })



# INDEPENDENT FINALIZATION AND DIAGNOSTIC STATUS

independent = read_json(
    "independent_recovery_progress.json"
)

independent_done = (
    independent.get("blast_validated") is True
    and independent.get("archives_validated") == 8
    and independent.get("database_registered") is True
)

diagnostic_log = read_log(
    "orthovenn3_cafe5_complete_test_c.log"
)

diagnostic_folder = (
    RESULT / "cafe5_completed_diagnostic_28"
    / "analysis"
)

required_cafe_outputs = [
    "Base_family_results.txt",
    "Base_asr.tre",
    "Base_change.tab",
    "Base_clade_results.txt"
]

diagnostic_outputs = sum(
    (diagnostic_folder / name).is_file()
    and (diagnostic_folder / name).stat().st_size > 0
    for name in required_cafe_outputs
)

final_scores = re.findall(
    r"Final -lnL:\s*(\S+)",
    diagnostic_log
)

best_lambdas = re.findall(
    r"Best match is:\s*(\S+)",
    diagnostic_log
)

diagnostic_finite = False

try:
    diagnostic_finite = (
        bool(final_scores)
        and math.isfinite(float(final_scores[-1]))
        and bool(best_lambdas)
        and math.isfinite(float(best_lambdas[-1]))
        and float(best_lambdas[-1]) > 0
    )
except (ValueError, IndexError):
    pass

diagnostic_done = (
    "COMPLETE CAFE5 DIAGNOSTIC SUCCESSFUL"
    in diagnostic_log
    and diagnostic_outputs == 4
    and diagnostic_finite
)

stage9_key = (
    "Computing expansion and contraction "
    "of othologous clusters"
)

if phy_done and not stage9_done:

    if diagnostic_done:

        stages[stage9_key] = "Pending"

        auto = dict(auto)

        for key in [
            "epsilon",
            "likelihood_evaluations",
            "finite_likelihoods",
            "nonfinite_likelihoods",
            "cafe5_tests_with_outputs",
            "cafe5_tests_total"
        ]:
            auto.pop(key, None)

        auto.update({
            "stage": 9,
            "recovery_active": False,
            "r8s_validated": True,
            "diagnostic_validated": True,
            "diagnostic_genomes": 28,
            "diagnostic_families": 100,
            "original_genomes": 29,
            "diagnostic_outputs": 4,
            "lambda": best_lambdas[-1],
            "final_negative_log_likelihood":
                float(final_scores[-1]),
            "all_validated": False,
            "message": (
                "STAGE 9: CAFE5 diagnostic SUCCESSFUL | "
                "28-genome diagnostic completed | "
                "100 families | "
                "4/4 output files validated | "
                f"Lambda: {best_lambdas[-1]} | "
                f"Final -lnL: {final_scores[-1]} | "
                "Full gene family analysis pending | "
                "All original 29-genome results preserved"
            )
        })

    if independent_done:

        auto["independent_finalization"] = "Completed"
        auto["blast_validated"] = True
        auto["archives_validated"] = 8

        auto["message"] = (
            auto.get("message", "")
            + " | BLAST completed | "
            "8/8 independent archives validated"
        )

# Count independent finalization as a recovery milestone,
# without marking the actual task Done.


completed_stages = sum(
    value == "Completed" for value in stages.values()
)


if independent_done and not stage10_done:
    completed_stages += 1

auto["completed_milestones"] = completed_stages
auto["total_milestones"] = 10
auto["percent"] = completed_stages * 10


data = {
    "task_id": TASK,
    "updated_utc": datetime.now(timezone.utc).isoformat(),
    "completed_stages": completed_stages,
    "total_stages": len(stages),
    "overall_percent": round(
        completed_stages / len(stages) * 100, 2
    ),
    "stages": stages,
    "collinearity": {
        "completed": completed_pairs,
        "total": 435,
        "percent": round(completed_pairs / 435 * 100, 2),
        "validated": s3_done
    },
    "phylogeny": phy_details,
    "automatic_pipeline": auto,
    "all_validated": (
        stage10_done
        and s1_done
        and s2_done
        and s3_done
        and relationship_done
    )
}


# ALL29 SCIENTIFIC REQUIREMENT

if not data.get("all_validated"):

    data["stages"][
        "Computing expansion and contraction "
        "of othologous clusters"
    ] = "Pending"

    data["stages"]["Done"] = "Pending"

    data["automatic_pipeline"].update({
        "required_genomes": 29,
        "original_genomes": 29,
        "accepted_final_model_genomes": None,
        "all29_required": True,
        "diagnostic_28_only": True,
        "all_validated": False,
        "message": (
            "ALL 29 GENOMES REQUIRED | "
            "Original 29-genome results preserved | "
            "28-genome analysis is diagnostic only | "
            "29-genome CAFE5 numerical correction pending | "
            "BLAST completed | "
            "8/8 independent archives validated"
        )
    })


# FINAL WEBSITE SCOPE WITHOUT CAFE5

completion_file = (
    RESULT / "website_finalization"
    / "website_completion.json"
)

if completion_file.is_file():

    completion = json.loads(
        completion_file.read_text()
    )

    website_ready = (
        completion.get("task_id") == TASK
        and completion.get("website_completed") is True
        and completion.get("genomes") == 29
        and completion.get("cafe5_required_for_website") is False
        and completion.get("download_archives_validated") == 8
        and s1_done
        and s2_done
        and s3_done
        and relationship_done
        and phy_done
        and independent_done
    )

    if website_ready:

        cafe_stage = (
            "Computing expansion and contraction "
            "of othologous clusters"
        )

        data["stages"][cafe_stage] = (
            "Skipped - separate analysis"
        )

        data["stages"]["Done"] = "Completed"

        required = {
            key: value
            for key, value in data["stages"].items()
            if key != cafe_stage
        }

        if all(
            value == "Completed"
            for value in required.values()
        ):

            data["completed_stages"] = len(required)
            data["total_stages"] = len(required)
            data["overall_percent"] = 100
            data["all_validated"] = True

            data["website_completed"] = True
            data["validation_scope"] = (
                "Website analyses excluding CAFE5"
            )

            data["cafe5_required"] = False
            data["cafe5_validated"] = False
            data["cafe5_status"] = "Separate analysis"

            data["automatic_pipeline"] = {
                "stage": 10,
                "completed_milestones": len(required),
                "total_milestones": len(required),
                "percent": 100,
                "required_genomes": 29,
                "original_genomes": 29,
                "all29_required": True,
                "all_validated": True,
                "website_completed": True,
                "cafe5_required": False,
                "cafe5_validated": False,
                "blast_validated": True,
                "archives_validated": 8,
                "recovery_active": False,
                "message": (
                    "WEBSITE ANALYSIS COMPLETED | "
                    "All 29 genomes retained | "
                    "All required website stages completed | "
                    "8/8 download archives validated | "
                    "CAFE5 excluded for separate analysis"
                )
            }


output = RESULT / "real_progress.json"
temporary = RESULT / "real_progress.json.tmp"

temporary.write_text(json.dumps(data, indent=2))
os.replace(temporary, output)

print(json.dumps(data, indent=2))
