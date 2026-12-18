import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import time


def wait_with_usage(child, timeout):
    """Measure the individual workflow child, even after an earlier peak."""
    deadline = time.monotonic() + timeout
    requested_stop = False
    while True:
        pid, status, usage = os.wait4(child.pid, os.WNOHANG)
        if pid:
            child.returncode = os.waitstatus_to_exitcode(status)
            return (124 if requested_stop else child.returncode), usage
        left = deadline - time.monotonic()
        if left > 0:
            time.sleep(min(left, 0.25))
            continue
        try:
            os.killpg(child.pid, signal.SIGKILL if requested_stop else signal.SIGTERM)
        except ProcessLookupError:
            pass
        if requested_stop:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            return 124, usage
        requested_stop = True
        deadline = time.monotonic() + 8

p = argparse.ArgumentParser()
p.add_argument("repo", type=Path)
p.add_argument("library", type=Path)
p.add_argument("reference", type=Path)
p.add_argument("fixture", type=Path)
p.add_argument("out", type=Path)
p.add_argument("policy", choices=["legacy", "all", "pass_only"])
p.add_argument("--timeout", type=int, default=720)
p.add_argument("--run", action="store_true")
p.add_argument("--profile", action="store_true")
p.add_argument("--class-scope", choices=["legacy", "I", "II", "both"], default="legacy")
p.add_argument("--class-i-lengths", nargs="+", type=int)
p.add_argument("--class-ii-lengths", nargs="+", type=int)
p.add_argument("--hla", action="append", default=[])
p.add_argument("--netmhcpan-archive", type=Path)
p.add_argument("--netmhciipan-archive", type=Path)
p.add_argument("--predictor-timeout", type=int, default=3600)
a = p.parse_args()
archives = {name: path for name, path in (("netmhcpan", a.netmhcpan_archive),
                                         ("netmhciipan", a.netmhciipan_archive)) if path}
if archives and (not a.run or not a.hla):
    p.error("official prediction requires --run and explicit --hla declarations")
if a.predictor_timeout < 1:
    p.error("predictor timeout must be positive")

resources = {
    "genome_fasta": "genome/GRCh38.primary_assembly.genome.fa",
    "genome_fai": "genome/GRCh38.primary_assembly.genome.fa.fai",
    "annotation_gtf": "gencode/gencode.v50.primary_assembly.annotation.gtf.gz",
    "transcript_fasta": "gencode/gencode.v50.transcripts.fa.gz",
    "protein_coding_transcript_fasta": "gencode/gencode.v50.pc_transcripts.fa.gz",
    "protein_fasta": "gencode/gencode.v50.pc_translations.fa.gz",
    "selenocysteine_metadata": "gencode/gencode.v50.metadata.Selenocysteine.gz",
    "mane_gtf": "mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz",
    "mane_summary": "mane/MANE.GRCh38.v1.5.summary.txt.gz",
}
resources = {"reference." + role: {
    "path": str(a.reference / path), "required": True, "source": "GENCODE and MANE pinned public reference",
    "version": "GRCh38.p14" if role.startswith("genome_") else ("1.5" if role.startswith("mane_") else "50"),
    **({"resource_id":"gencode_primary_assembly_all_catalogs_mane_supplemental_v1"}
       if role == "annotation_gtf" else {})
} for role, path in resources.items()}

a.out.mkdir(exist_ok=True)
config = {"work_dir": str(a.out/"work"), "mode": "predict" if archives else "sequence_only", "samples": [
    {"sample_id": "synthetic", "patient_id": "synthetic"}],
    "inputs": [{"input_id": name, "input_role": role, "path": str(a.fixture/f"{name}.vcf.gz"),
                "sample_id": "synthetic", "vcf_sample_id": name,
                "binding_reason": "Fixed artificial genome-wide test inputs"}
               for name,role in [("tumor","somatic_vcf"), ("normal","germline_vcf")]],
    "hla": {"synthetic": a.hla} if a.hla else {}, "synthetic": True,
    "core": {"resources": resources,"scientific":{"genome_assembly":"GRCh38.p14"},
             **({"somatic_vcf_filter":{"mode":a.policy}} if a.policy != "legacy" else {})}}
peptides = {}
if a.class_scope != "legacy":
    peptides["classes"] = ["I", "II"] if a.class_scope == "both" else [a.class_scope]
for name, lengths in (("class_i_lengths", a.class_i_lengths), ("class_ii_lengths", a.class_ii_lengths)):
    if lengths:
        peptides[name] = lengths
if peptides:
    config["core"]["peptides"] = peptides
if archives:
    config["predictors"] = {name: {"archive": str(path.resolve()),
        "options": {"timeout_seconds": a.predictor_timeout}} for name, path in archives.items()}
yaml = a.out/"workflow.yaml"
yaml.write_text(json.dumps(config,indent=2)+"\n")
env = os.environ | {"NEO_WORKFLOW_R_LIB":str(a.library),"NEO_WORKFLOW_PROGRESS":"1"}
if a.profile:
    env["NEO_WORKFLOW_PROFILE"] = "1"
records = []
for stage in (["prepare"] if archives else []) + ["preflight"] + (["run", "reopen"] if a.run else []):
    args = [str(a.repo/"scripts/neoantimon2"), stage, str(yaml)]
    started = time.time()
    with (a.out/f"{stage}.log").open("w") as stream:
        child = subprocess.Popen(args, stdout=stream, stderr=subprocess.STDOUT, env=env,
                                 start_new_session=True)
        code, usage = wait_with_usage(child, a.timeout)
    records.append({"stage":stage,"exit":code,"started_epoch":started,"ended_epoch":time.time(),
                    "elapsed_seconds":time.time()-started,
                    "cpu_seconds":usage.ru_utime+usage.ru_stime,
                    "peak_rss_kib":round(usage.ru_maxrss/(1024 if os.uname().sysname=="Darwin" else 1)),
                    "policy":a.policy,"profile":a.profile})
    (a.out/"timings.json").write_text(json.dumps(records,indent=2)+"\n")
    if code and not (stage == "run" and code == 4):
        break

last = records[-1]
if last["stage"] == "reopen" and last["exit"] == 0 and records[-2]["exit"] == 4:
    raise SystemExit(4)
raise SystemExit(last["exit"])
