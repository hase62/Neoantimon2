import argparse
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import time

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
a = p.parse_args()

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
config = {"work_dir": str(a.out/"work"), "mode": "sequence_only", "samples": [
    {"sample_id": "synthetic", "patient_id": "synthetic"}],
    "inputs": [{"input_id": name, "input_role": role, "path": str(a.fixture/f"{name}.vcf.gz"),
                "sample_id": "synthetic", "vcf_sample_id": name,
                "binding_reason": "Fixed artificial genome-wide test inputs"}
               for name,role in [("tumor","somatic_vcf"), ("normal","germline_vcf")]],
    "hla": {}, "synthetic": True,
    "core": {"resources": resources,"scientific":{"genome_assembly":"GRCh38.p14"},
             **({"somatic_vcf_filter":{"mode":a.policy}} if a.policy != "legacy" else {})}}
yaml = a.out/"workflow.yaml"
yaml.write_text(json.dumps(config,indent=2)+"\n")
env = os.environ | {"NEO_WORKFLOW_R_LIB":str(a.library),"NEO_WORKFLOW_PROGRESS":"1"}
if a.profile:
    env["NEO_WORKFLOW_PROFILE"] = "1"
records = []
for stage in ["preflight"] + (["run", "reopen"] if a.run else []):
    args = [str(a.repo/"scripts/neoantimon2"), stage, str(yaml)]
    started = time.time()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with (a.out/f"{stage}.log").open("w") as stream:
        child = subprocess.Popen(args, stdout=stream, stderr=subprocess.STDOUT, env=env,
                                 start_new_session=True)
        try:
            code = child.wait(a.timeout)
        except subprocess.TimeoutExpired:
            os.killpg(child.pid, signal.SIGTERM)
            try:
                child.wait(8)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL)
                child.wait()
            code = 124
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    records.append({"stage":stage,"exit":code,"started_epoch":started,"ended_epoch":time.time(),
                    "elapsed_seconds":time.time()-started,
                    "cpu_seconds":(after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime),
                    "peak_rss_kib_child_max":round(after.ru_maxrss/(1024 if os.uname().sysname=="Darwin" else 1)),
                    "policy":a.policy,"profile":a.profile})
    (a.out/"timings.json").write_text(json.dumps(records,indent=2)+"\n")
    if code: break
