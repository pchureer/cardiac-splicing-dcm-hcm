#!/usr/bin/env python3
# 210_add_adapter_to_v1_1.py
#
# Supplement M1 says the adapter file used for trimming is "deposited with the code". It is not in v1.1.
# This script adds it BEFORE the Zenodo record is published. It refuses to do anything once the record is public.
#
#   export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
#   cd /data/project/chureeratp/RNA/HEART
#   python 210_add_adapter_to_v1_1.py            read-only: the facts, and what would be done      <- start here
#   python 210_add_adapter_to_v1_1.py apply      add the file, commit, move the tag v1.1, push, replace the code archive on the draft
#
# What `apply` does, in order, stopping at the first thing that is not as expected:
#   1. copies the adapter file to deposit_pkg/tables/adapters.fa (only a file with the md5 that M1 states, 158 sequences)
#      and the two helper scripts 209 and 210; adds a short section to CHANGES_v1.1.md; rebuilds MANIFEST.tsv
#   2. commits, and moves the tag v1.1 to the new commit (the tag is some hours old and nothing published cites it yet)
#   3. pushes the branch and the moved tag (git asks for the GitHub user name and token)
#   4. runs the upload step of 208: the code archive on the Zenodo draft is replaced and all three md5 are checked
# It also prints, read-only, what the archive metadata says about the six unused MAGNet runs.
#
# It uses the functions of 208_deposit_v1_1.py, which must be in the same directory. Nothing is published.

import collections
import glob
import hashlib
import importlib.util
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("dep208", os.path.join(HERE, "208_deposit_v1_1.py"))
if spec is None or not os.path.isfile(os.path.join(HERE, "208_deposit_v1_1.py")):
    sys.exit("208_deposit_v1_1.py must be in the same directory as this script")
d = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d)

ROOT, PKG = d.ROOT, d.PKG
WANT_MD5 = os.environ.get("WANT_MD5", "bc8695df12649aa8dc45b784a3e4bddc")       # the md5 printed in Supplement M1
WANT_SEQS = int(os.environ.get("WANT_SEQS", "158"))
SCRIPT_DIR = os.environ.get("SCRIPT_DIR", "/data/home/chureeratp/run/RNA")
EXTRA_CANDIDATES = os.environ.get("ADAPTER_CANDIDATES", "/data/project/chureeratp/fastq/adapters.fa /data/home/chureeratp/fastq/run/adapters.fa").split()
DEST = "tables/adapters.fa"
HELPERS = [("209_pre_appeal_checks.sh", "scripts/cluster/209_pre_appeal_checks.sh"), (os.path.basename(__file__), "scripts/" + os.path.basename(__file__))]
SIX = ["SRR10676841", "SRR10676842", "SRR10676862", "SRR10676986", "SRR10677014", "SRR10677031"]
PHENO = os.path.join(ROOT, "filereport_read_run_PRJNA595151_withpheno.tsv")
say, die = d.say, d.die


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fasta_facts(path):
    """(number of sequences, lines that are neither a header nor nucleotides)"""
    n, bad = 0, 0
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                n += 1
            elif not re.match(r"^[ACGTUNRYKMSWBDHVacgtunrykmswbdhv]+$", s):
                bad += 1
    return n, bad


def adapter_census():
    """Which adapter file do the per-sample scripts of THIS project name?"""
    paths, n = collections.Counter(), 0
    for s in glob.glob(os.path.join(SCRIPT_DIR, "torunSTARhg38gencode4[69]_*.sh")):
        run = os.path.basename(s).split("_", 1)[1][:-3]
        if not os.path.isdir(os.path.join(ROOT, run)):
            continue                                        # a script of another project
        n += 1
        with open(s, "r", errors="replace") as fh:
            m = re.search(r"ILLUMINACLIP:([^:\s]+)", fh.read())
        paths[m.group(1) if m else "(no ILLUMINACLIP found)"] += 1
    return n, paths


def six_magnet_runs():
    say("\n--- the six unused runs of the MAGNet project: what the archive metadata says")
    if not os.path.isfile(PHENO):
        say(f"      {os.path.basename(PHENO)} not found; nothing examined")
        return
    with open(PHENO, "r", errors="replace") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh]
    keep = [i for i, h in enumerate(head) if re.search(r"etiolog|disease|diagnos|pheno|group|condition|status|characteristic|source_name|sample_title|sample_alias|title", h, re.I)]
    run_col = next((i for i, h in enumerate(head) if h.strip().lower() in ("run_accession", "run")), 0)
    say(f"      file: {os.path.basename(PHENO)}, {len(rows)} runs, {len(head)} columns")
    say("      columns shown: " + ", ".join(head[i] for i in keep))
    found = 0
    for r in rows:
        if len(r) > run_col and r[run_col] in SIX:
            found += 1
            say("      " + r[run_col] + " | " + " | ".join((r[i] if i < len(r) else "")[:60] for i in keep))
    say(f"      of the six runs, found: {found}")
    for i in keep:
        vals = collections.Counter((r[i] if i < len(r) else "") for r in rows)
        if 2 <= len(vals) <= 12:                            # a column that looks like a group label
            say(f"      tally of column '{head[i]}': " + "; ".join(f"{k or '(empty)'} = {v}" for k, v in vals.most_common()))


def survey():
    pf = d.preflight()
    st = d.load_state()
    say(f"deposit tree: {PKG}   HEAD {pf['head'][:12]}   tag v1.1 {'present' if pf['has_new'] else 'MISSING'}")
    problems = []
    if not pf["has_new"]:
        problems.append("there is no tag v1.1: run the steps of 208 first")
    tag = d.git("rev-parse", "v1.1^{commit}", check=False).strip()
    if pf["has_new"] and tag != pf["head"]:
        problems.append("HEAD is not the commit of tag v1.1")
    dirty = [l for l in d.git("status", "--porcelain").splitlines() if l.strip()]
    already = os.path.isfile(os.path.join(PKG, DEST)) and DEST in d.git("ls-files", DEST)
    if dirty:
        problems.append(f"the deposit tree has {len(dirty)} uncommitted change(s), e.g. {dirty[0]}")

    say("\n--- adapter file")
    n, paths = adapter_census()
    say(f"      per-sample scripts of this project examined: {n}")
    for p, c in paths.most_common():
        say(f"      {c:5d} script(s) name {p}")
    if n == 0:
        problems.append("no per-sample script of this project was found: the adapter path could not be examined")
    cands = [p for p in paths if p.startswith("/")] + [c for c in EXTRA_CANDIDATES if c not in paths]
    source = None
    for c in cands:
        if not os.path.isfile(c):
            say(f"      {c}: does not exist" + ("   <- named by the scripts" if c in paths else ""))
            if c in paths:
                say("            (the file the scripts name is gone; a copy is accepted only if it has the md5 stated in M1)")
            continue
        m = md5(c)
        nseq, bad = fasta_facts(c)
        ok = m == WANT_MD5 and nseq == WANT_SEQS and bad == 0
        say(f"      {c}: md5 {m}, {nseq} sequences, {bad} non-sequence line(s)   [{'= Supplement M1' if ok else 'NOT the file described in M1'}]"
            + ("   <- named by the scripts" if c in paths else ""))
        if c in paths and not ok:
            problems.append(f"the adapter file that the scripts name ({c}) is not the file described in Supplement M1. "
                            f"Nothing is added; M1 has to be corrected instead - paste this output")
        if ok and source is None:
            source = c
    if source is None:
        problems.append(f"no file with md5 {WANT_MD5} and {WANT_SEQS} sequences was found")
    else:
        say(f"      file to deposit: {source}  ->  {DEST}")
    if already:
        say(f"      {DEST} is already in the deposit")

    six_magnet_runs()

    say("\n--- Zenodo")
    did = st.get("draft_id")
    code, js = d.api("GET", f"/api/records/{did}", auth=False) if did else (0, None)
    published = code == 200
    say(f"      record {did}: " + ("PUBLISHED - its files are frozen" if published else f"not public (HTTP {code}); still a draft"))
    if published:
        problems.append("the Zenodo record is already published. The deposit is not changed; the sentence in Supplement M1 is corrected instead")
    if not published and not os.path.isfile(d.TOKEN_FILE):
        problems.append(f"{d.TOKEN_FILE} is not there: the last step replaces the archive on the Zenodo draft and needs the token "
                        f"(scope deposit:write, one line, chmod 600)")
    missing = [s for s, _ in HELPERS if not os.path.isfile(os.path.join(ROOT, s))]
    if missing:
        problems.append("not in the project directory: " + ", ".join(missing))
    st["_named_by_all"] = bool(source) and len(paths) == 1 and source in paths
    st["_n_scripts"] = n
    return pf, st, source, already, problems


def apply(pf, st, source):
    d.confirm("Add the adapter file to the deposit, move tag v1.1, push, and replace the code archive on the Zenodo draft?", "apply")
    shutil.copyfile(source, os.path.join(PKG, DEST))
    for s, dest in HELPERS:
        os.makedirs(os.path.dirname(os.path.join(PKG, dest)), exist_ok=True)
        shutil.copyfile(os.path.join(ROOT, s), os.path.join(PKG, dest))
    ch = os.path.join(PKG, "CHANGES_v1.1.md")
    text = open(ch).read().split("\n## Added before publication\n")[0].rstrip("\n")
    text += ("\n\n## Added before publication\n\n"
             "Three files were added to version 1.1 on the day it was made, before the Zenodo record was published. The tag v1.1\n"
             "was moved to the commit that holds them; the archive on Zenodo is made from that commit.\n\n"
             f"- `{DEST}`: " + (f"the adapter file named by all {st.pop('_n_scripts')} per-sample trimming scripts of this project"
                                 if st.pop("_named_by_all") else "the adapter file described in Supplementary Information M1")
             + f" ({WANT_SEQS} sequences, md5 `{WANT_MD5}`). Version 1.0 did not hold it.\n"
             f"- `{HELPERS[0][1]}`: read-only checks of Table S13 and of the adapter file.\n"
             f"- `{HELPERS[1][1]}`: the script that added these files.\n")
    with open(ch, "w") as fh:
        fh.write(text)
    st.pop("_named_by_all", None); st.pop("_n_scripts", None)
    expected = {DEST, "CHANGES_v1.1.md", "MANIFEST.tsv"} | {dest for _, dest in HELPERS}
    d.git("add", "-f", "--", *[dest for _, dest in HELPERS])
    d.git("add", "-A", ".")
    d.write_manifest(st)
    d.git("add", "-A", ".")
    recs = [r for r in d.git("diff", "--cached", "--name-status", "-z").split("\0") if r != ""]
    staged = dict(zip(recs[1::2], recs[0::2]))
    if set(staged) != expected or any(v.startswith("D") for v in staged.values()):
        d.git("reset", "-q")
        die(f"the staged files are not the expected five: {sorted(staged)}. The staging was undone; nothing was committed.")
    if md5(os.path.join(PKG, DEST)) != WANT_MD5:
        d.git("reset", "-q")
        die("the copied adapter file does not have the expected md5")
    old = pf["head"]
    d.git("commit", "-q", "-m", "v1.1: add the Trimmomatic adapter file named in Supplement M1 and two check scripts (before publication)")
    new = d.git("rev-parse", "HEAD").strip()
    d.git("tag", "-f", "-a", "v1.1", "-m", f"Version 1.1 ({st.get('doi')})")
    say(f"\ncommitted {new[:12]} on top of {old[:12]}; tag v1.1 moved. Files in git now: {len(d.git('ls-files').splitlines())}")
    say("git will ask twice for your GitHub user name and token (branch, then tag).")
    d.git("push", "origin", pf["branch"], show=True)
    d.git("push", "-f", "origin", "refs/tags/v1.1", show=True)
    refs = d.remote_refs()
    if refs.get("refs/heads/" + pf["branch"]) != new or refs.get("refs/tags/v1.1^{}") != new:
        die(f"after the push GitHub does not show {new[:12]} for both the branch and the tag. Paste this output.")
    say(f"pushed and verified: {pf['branch']} and v1.1 are at {new[:12]} on GitHub.")
    st["commit"] = new
    st["amended_from"] = old
    d.save_state(st)
    say("\n==================== replacing the code archive on the Zenodo draft ====================")
    d.upload()


def main():
    step = sys.argv[1] if len(sys.argv) > 1 else "plan"
    if step not in ("plan", "apply"):
        die("use: plan (default) or apply")
    pf, st, source, already, problems = survey()
    if already and not problems:
        say("\nThe adapter file is already in the deposit. Nothing to do here; if the Zenodo draft still holds the old archive, run:  YES=1 python 208_deposit_v1_1.py upload")
        return
    if problems:
        say("\nNOT DONE:")
        for q in problems:
            say("   - " + q)
        sys.exit(1)
    if step == "plan":
        say("\nPLAN OK. Nothing was written. To do it:   YES=1 python " + os.path.basename(__file__) + " apply")
        return
    apply(pf, st, source)


if __name__ == "__main__":
    main()
