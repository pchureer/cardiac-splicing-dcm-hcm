#!/usr/bin/env python3
# 208_deposit_v1_1.py
#
# Deposit version 1.1: GitHub tag v1.1 and a new version of the Zenodo record.
# It ADDS to the v1.0 tree in deposit_pkg/ from an explicit list; it does not re-harvest the project directory.
#
#   export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH      (Python 3.8 or newer; no extra packages)
#   cd /data/project/chureeratp/RNA/HEART
#
#   python 208_deposit_v1_1.py plan      read-only: what would be added / replaced, and the gates     <- start here
#   python 208_deposit_v1_1.py build     copy the files into deposit_pkg/ (no commit)
#   python 208_deposit_v1_1.py draft     Zenodo: new-version draft, keep the old files, reserve the DOI (nothing is published)
#   python 208_deposit_v1_1.py commit    write the v1.1 notes with the DOI, rebuild MANIFEST, gates, commit, tag v1.1
#   python 208_deposit_v1_1.py push      push the branch and the tag to GitHub
#   python 208_deposit_v1_1.py upload    code zip + additional-cohort event tables to the Zenodo draft, md5 check
#   python 208_deposit_v1_1.py status    where things stand
#   python 208_deposit_v1_1.py all       the six steps in order; asks before each step that changes anything
#
# The script never publishes the Zenodo record. Publishing is one click in the browser, after you have looked at the draft.
#
# Never deposited: anything under geno/ or screen_ext/ (genotypes, gt.txt, identity_metrics, kinship), VCF/BCF,
# per-sample variant, carrier or allele-count tables, backups (.bak*). The one exception is the list of the 3,820 panel
# SITES (no genotype in it), which is checked for its structure before it is copied.
#
# Settings (environment variables):
#   ROOT          project directory                      default /data/project/chureeratp/RNA/HEART
#   PKG           the v1.0 git working tree              default $ROOT/deposit_pkg
#   YES=1         do not ask for confirmation
#   EXTRA_SCRIPTS space-separated script names to add although they are numbered below 172
#   UPDATE_TABLES space-separated tables (paths as in the deposit, e.g. tables/x.tsv) to replace with the current file
#   CITE_EMAIL    replace the contact e-mail in CITATION.cff (optional)
#   DRAFT_ID, NEW_DOI   if you made the new version by hand in the browser: give both to `draft`
#   ZENODO_BASE   default https://zenodo.org  (https://sandbox.zenodo.org for a rehearsal)
#   The Zenodo token is read from ~/.zenodo_token (chmod 600). Delete that file when the record is published.

import datetime
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
import zipfile

ROOT = os.path.abspath(os.environ.get("ROOT", "/data/project/chureeratp/RNA/HEART"))
PKG = os.path.abspath(os.environ.get("PKG", os.path.join(ROOT, "deposit_pkg")))
STATE = os.path.join(ROOT, "deposit_v1_1_state.json")
OLD_TAG, NEW_TAG, NEW_VERSION = "v1.0", "v1.1", "1.1"
OLD_HASH = os.environ.get("OLD_HASH", "b1e4b92")
EXPECT_REMOTE = os.environ.get("EXPECT_REMOTE", "pchureer/cardiac-splicing-dcm-hcm")
ZENODO = os.environ.get("ZENODO_BASE", "https://zenodo.org").rstrip("/")
OLD_RECORD = os.environ.get("OLD_RECORD", "23681815")
OLD_DOI = "10.5281/zenodo.23681815"
OLD_CODE_ZIP = "cardiac-splicing-dcm-hcm-v1.0.zip"
OLD_EVENTS_ZIP = "events-v1.0.zip"
OLD_EVENTS_MD5 = os.environ.get("OLD_EVENTS_MD5", "4f8352b9406d9e9d78779c9763136886")
NEW_CODE_ZIP = "cardiac-splicing-dcm-hcm-v1.1.zip"
NEW_EVENTS_ZIP = "events-additional-cohorts-v1.1.zip"
TOKEN_FILE = os.path.expanduser(os.environ.get("ZENODO_TOKEN_FILE", "~/.zenodo_token"))
YES = os.environ.get("YES") == "1"
MIN_NEW = 172          # numbered scripts from here on that are not in v1.0 are added

# The tables behind Table S13 and Table S14 (written by 199 and 200 in ROOT)
NEW_TABLES = ["small_cohorts_REPORT.txt", "small_cohorts_concordance.tsv",
              "concordance_by_cohort_and_type.tsv", "concordance_by_type_REPORT.txt"]
# The event tables of the additional cohorts (written by 199; Zenodo only, like events/ in v1.0)
TAGS = ["Naples_DCMvsCTRL", "Amsterdam_DCMvsCTRL", "Amsterdam_HCMvsCTRL", "Amsterdam_DCMvsHCM", "GSE89714_HCMvsCTRL"]
TYPES = ["SE", "MXE", "A3SS", "A5SS", "RI"]
NEW_EVENTS = [f"{et}_{tag}.all_events.tsv" for tag in TAGS for et in TYPES]
# Scripts the manuscript depends on: the run stops if one of them is not in ROOT
REQUIRED_SCRIPTS = ["194_small_cohorts_rmats.sbatch", "194s_split_rmats.sh", "198_screen_extension.sbatch",
                    "199_small_cohorts_phase2.sbatch", "200_concordance_by_cohort_and_type.sh"]
# Scripts that the manuscript names or that the new scripts call. They are added if v1.0 does not hold them
# (v1.0's .gitignore has *genotyp*, which may have kept 27_genotype_concordance.sbatch out without a message).
CALLED_SCRIPTS = ["27_genotype_concordance.sbatch", "28_identity_metrics.py", "45_cohort_slopes.py", "phase2_diffsplice_v2.py"]
# Unnumbered batch scripts of the first runs (September 2026), read on 15 Dec: rMATS for MAGNet at --readLength 50,
# BAM indexing for the replication cohorts, and the drivers of the first statistical model. Added as the record of those runs.
EARLY_DRIVERS = ["torunrmatsmagnet.sh", "run_hcm_rmats.sh", "run_phase2.sh", "run_phase2_rest.sh", "index_replication.sh"]
# Scripts of analyses that are not in the paper (TTN carrier screen, variant calls, allele-specific expression). Never added.
NOT_IN_PAPER = ["analyze_ase.py", "run_ase.sh", "rna_vs_wes_validation.sh", "snv_dcm_screen.sh", "tocheck166sample.sh", "compute_ttn_psi.py"]
PANEL_SOURCES = ["geno/panel.bed", "geno/panel.tsv"]
PANEL_DEST = "tables/identity_screen_panel_3820_sites.tsv"
PANEL_SITES = 3820

SCRIPT_KINDS = ("new script", "missing script", "early script", "changed script")
ANY_SCRIPT_EXT = re.compile(r"\.(py|sh|sbatch|R|r)$")
SCRIPT_RE = re.compile(r"^(\d{2,3})([a-z]?)_[A-Za-z0-9_.\-]+\.(py|sh|sbatch|R|r)$")
# Paths that are never copied (applied to everything that is not code)
NAME_REFUSE = [r"\.vcf(\.gz)?$", r"\.bcf$", r"\.g?vcf", r"kinship", r"identity_metrics", r"(^|/)gt\.txt$", r"(^|/)geno/",
               r"(^|/)screen_ext/", r"relatedness", r"\.bim$", r"\.fam$", r"\.pgen$", r"\.pvar$", r"\.psam$", r"genotyp",
               r"snv", r"carrier", r"(^|/)ase(_|/)", r"_calls\.", r"(^|/)validation/", r"(rna|wes|matched)\.final\.tsv$",
               r"pileup", r"\.bak", r"~$", r"\.swp$"]
CONSEQ = re.compile(r"\b(frameshift|stopgain|stoploss|stop_gained|nonsynonymous|missense_variant|"
                    r"splice_(donor|acceptor)_variant)\b", re.I)
GT = re.compile(r"(^|\t)[01.][/|][01.](:|\t|$)")
POS = re.compile(r"chr[0-9XYM]{1,2}[:\t]\d+")
ALLELE = re.compile(r"(->[ACGTN]+\b|\b[ACGTN]+>[ACGTN]+\b)")
SECRET = re.compile(r"ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|access_token=[A-Za-z0-9]{20,}|Bearer [A-Za-z0-9]{30,}")
PERSAMPLE_HEAD = re.compile(r"kinship|ibs0|n_het|\b(ref|alt)_?(count|depth|reads)\b", re.I)


def say(*a):
    print(*a, flush=True)


def die(msg):
    say("\n*** STOPPED: " + msg)
    sys.exit(1)


def confirm(question, word):
    if YES:
        return
    say(f"\n{question}")
    try:
        ans = input(f'Type "{word}" to go on, anything else to stop here: ').strip()
    except EOFError:
        ans = ""
    if ans != word:
        say("Stopped here. Nothing further was changed.")
        sys.exit(0)


def git(*args, check=True, stdin=None, show=False):
    """git inside PKG (plain `cd`, because the cluster's git is too old for `git -C`)."""
    if show:
        r = subprocess.run(["git"] + list(args), cwd=PKG)
        if check and r.returncode != 0:
            die("git " + " ".join(args) + f" failed (exit {r.returncode})")
        return ""
    r = subprocess.run(["git"] + list(args), cwd=PKG, input=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if check and r.returncode != 0:
        die("git " + " ".join(args) + " failed:\n" + r.stderr.decode(errors="replace"))
    return r.stdout.decode(errors="replace")


def load_state():
    if os.path.exists(STATE):
        with open(STATE) as fh:
            return json.load(fh)
    return {}


def save_state(st):
    with open(STATE, "w") as fh:
        json.dump(st, fh, indent=1, sort_keys=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ the tree as it is
def preflight():
    if not os.path.isdir(os.path.join(PKG, ".git")):
        die(f"{PKG} is not a git working tree. Set PKG=... to the directory that was pushed as v1.0.")
    old = git("rev-parse", "--verify", OLD_TAG + "^{commit}").strip()
    if not old.startswith(OLD_HASH):
        die(f"tag {OLD_TAG} in {PKG} is {old[:12]}, expected {OLD_HASH}... This is not the published v1.0 tree.")
    url = git("config", "--get", "remote.origin.url", check=False).strip()
    if EXPECT_REMOTE not in url:
        die(f"remote 'origin' is [{url}], expected one that contains {EXPECT_REMOTE}")
    head = git("rev-parse", "HEAD").strip()
    branch = git("rev-parse", "--abbrev-ref", "HEAD").strip()
    has_new = bool(git("tag", "-l", NEW_TAG).strip())
    if not has_new and head != old:
        die(f"HEAD ({head[:12]}) is not {OLD_TAG} ({old[:12]}) and there is no {NEW_TAG} tag: unexpected commits in {PKG}.")
    return {"old": old, "head": head, "branch": branch, "has_new": has_new, "url": url}


def v10_tree():
    """{path: blob} of everything in the v1.0 commit."""
    out = git("ls-tree", "-r", "-z", OLD_TAG)
    tree = {}
    for rec in out.split("\0"):
        if not rec:
            continue
        meta, path = rec.split("\t", 1)
        tree[path] = meta.split()[2]
    if len(tree) < 50:
        die(f"the {OLD_TAG} commit lists only {len(tree)} files; that cannot be the deposit. Nothing was examined.")
    return tree


def blob_ids(paths):
    """git blob id of each existing file (content hash, follows symlinks)."""
    paths = [p for p in paths if os.path.isfile(p)]
    if not paths:
        return {}
    out = git("hash-object", "--stdin-paths", stdin=("\n".join(paths) + "\n").encode())
    ids = out.split()
    if len(ids) != len(paths):
        die("git hash-object returned a different number of ids than files")
    return dict(zip(paths, ids))


def is_script(name):
    return bool(SCRIPT_RE.match(name))


def script_dest(name):
    if "_patch_" in name:
        return "scripts/patches/" + name
    if name.endswith((".sh", ".sbatch")):
        return "scripts/cluster/" + name
    return "scripts/" + name


def source_of(path):
    """Where a deposited file came from in ROOT (171's layout)."""
    if path.startswith("scripts/"):
        return os.path.join(ROOT, os.path.basename(path))
    if path.startswith("tables/"):
        return os.path.join(ROOT, path[len("tables/"):])
    if path.startswith("figures/"):
        return os.path.join(ROOT, path[len("figures/"):])
    return None


# ------------------------------------------------------------------ gates
def name_refused(rel):
    return [p for p in NAME_REFUSE if re.search(p, rel, re.I)]


def screen_text(path, max_lines=400000):
    """Reasons why a text file looks like individual-level genetic data. Empty list = clean. Returns (reasons, lines read)."""
    reasons, n, head = [], 0, None
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            n += 1
            if n > max_lines:
                break
            if head is None and line.strip() and not line.startswith("#"):
                head = line
            if line.startswith("##fileformat=VCF"):
                reasons.append(f"line {n}: VCF header")
            if GT.search(line):
                reasons.append(f"line {n}: genotype field")
            if CONSEQ.search(line):
                reasons.append(f"line {n}: variant consequence term")
            if POS.search(line) and ALLELE.search(line):
                reasons.append(f"line {n}: position with alleles")
            if len(reasons) >= 5:
                break
    if head and PERSAMPLE_HEAD.search(head) and n > 200:
        reasons.append(f"header names a per-sample or per-pair quantity and the file has {n} lines (a summary has at most 200)")
    return reasons, n


def check_panel(path):
    """The panel must be a list of sites and nothing else."""
    sites, bad = 0, []
    with open(path, "r", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            s = line.rstrip("\n")
            if not s.strip() or s.startswith(("#", "track", "browser")):
                continue
            f = s.split("\t") if "\t" in s else s.split()
            if len(f) < 2 or len(f) > 8 or GT.search(s) or re.search(r"\b(SRR|ERR|DRR|SAMEA|SAMN)\d+", s):
                bad.append(i)
            elif not re.match(r"^(chr)?[0-9XYM]{1,2}$", f[0]) or not f[1].isdigit():
                if sites == 0 and i <= 2:
                    continue                      # a header line
                bad.append(i)
            else:
                sites += 1
    return sites, bad


# ------------------------------------------------------------------ survey
def survey(verbose=True):
    tree = v10_tree()
    dep_scripts = {os.path.basename(p): p for p in tree if p.startswith("scripts/")}
    srcs = {p: source_of(p) for p in tree if source_of(p)}
    ids = blob_ids(list(srcs.values()))
    changed = {"scripts": [], "figures": [], "tables": []}
    gone, same = [], 0
    for p, src in sorted(srcs.items()):
        if src not in ids:
            gone.append(p)
        elif ids[src] == tree[p]:
            same += 1
        else:
            changed[p.split("/")[0]].append(p)

    extra = set(os.environ.get("EXTRA_SCRIPTS", "").split())
    for name in list(extra):
        if not os.path.isfile(os.path.join(ROOT, name)):
            die(f"EXTRA_SCRIPTS names {name}, which is not in {ROOT}")
        if name in NOT_IN_PAPER:
            die(f"EXTRA_SCRIPTS names {name}: it belongs to an analysis that is not in the paper and is not deposited")
    new_scripts, older = [], []
    odd, unnumbered, missing_scripts = [], [], []
    for name in sorted(os.listdir(ROOT)):
        full = os.path.join(ROOT, name)
        if not os.path.isfile(full) or name in dep_scripts:
            continue
        m = SCRIPT_RE.match(name)
        if m:
            (new_scripts if int(m.group(1)) >= MIN_NEW else older).append(name)
        elif ANY_SCRIPT_EXT.search(name):                  # ends like a script but is not NNN_name.ext
            (odd if re.search(r"[^A-Za-z0-9_.\-]", name) or re.match(r"^\d", name) else unnumbered).append(name)
    called = []
    for name in CALLED_SCRIPTS:
        if name in dep_scripts:
            called.append((name, "in v1.0"))
        elif os.path.isfile(os.path.join(ROOT, name)):
            called.append((name, "NOT in v1.0 -> will be added"))
            for lst in (new_scripts, older, unnumbered):
                if name in lst:
                    lst.remove(name)
            missing_scripts.append(name)
        else:
            called.append((name, "NOT in v1.0 and NOT FOUND in the project directory"))
    # unnumbered scripts that a deposited or new script calls by name belong in the deposit too
    corpus = {}
    for path in [os.path.join(ROOT, n) for n in list(dep_scripts) + new_scripts + missing_scripts]:   # the scripts as they are now
        if os.path.isfile(path) and os.path.getsize(path) < 2 * 1024 * 1024:
            with open(path, "r", errors="replace") as fh:
                corpus[os.path.basename(path)] = fh.read()
    corpus.pop(os.path.basename(__file__), None)          # this script names files in its own lists; that is not a call
    unref, early = [], []
    for name in sorted(unnumbered):
        if name in NOT_IN_PAPER:                           # never added, whoever mentions it
            unref.append(name)
            continue
        if name in EARLY_DRIVERS:
            early.append(name)
            continue
        pat = re.compile(r"(?<![A-Za-z0-9_.\-])" + re.escape(name) + r"(?![A-Za-z0-9_\-])")
        users = sorted(k for k, text in corpus.items() if k != name and pat.search(text))
        if users or name in extra:
            missing_scripts.append(name)
            if not users:
                called.append((name, "NOT in v1.0, named in EXTRA_SCRIPTS -> will be added"))
                continue
            called.append((name, f"NOT in v1.0, called by {len(users)} deposited script(s), e.g. {users[0]} -> will be added"))
        else:
            unref.append(name)
    for name in list(older):
        if name in extra:
            older.remove(name)
            missing_scripts.append(name)
    new_scripts.sort()
    missing_scripts.sort()
    missing_required = [s for s in REQUIRED_SCRIPTS if s not in dep_scripts and s not in new_scripts + missing_scripts]
    missing_required += [n for n, w in called if "NOT FOUND" in w]
    missing_tables = [t for t in NEW_TABLES if not os.path.isfile(os.path.join(ROOT, t)) or os.path.getsize(os.path.join(ROOT, t)) == 0]
    missing_events = [e for e in NEW_EVENTS if not os.path.isfile(os.path.join(ROOT, e)) or os.path.getsize(os.path.join(ROOT, e)) == 0]

    # the panel is recognised by its place, not by the word "panel" in a name (other tables carry that word)
    panel = {"have": [p for p in tree if p in (PANEL_DEST, "tables/geno/panel.bed", "tables/geno/panel.tsv")], "src": None, "tried": []}
    for cand in PANEL_SOURCES:
        full = os.path.join(ROOT, cand)
        if os.path.isfile(full):
            n, bad = check_panel(full)
            panel["tried"].append(f"{cand}: {n:,} site lines, {len(bad)} other line(s)")
            if n == PANEL_SITES and not bad:
                panel["src"] = cand
                break
    # files in the deposit tree that git does not know or that differ from v1.0, other than what this script writes
    own = {"CHANGES_v1.1.md", "README.md", "CITATION.cff", "MANIFEST.tsv", "environment.yml"}
    stray = []
    for rec in git("status", "--porcelain", "-z").split("\0"):
        if len(rec) > 3:
            stray.append((rec[:2], rec[3:]))

    upd_tables = [t for t in os.environ.get("UPDATE_TABLES", "").split() if t]
    for t in upd_tables:
        if t not in changed["tables"]:
            die(f"UPDATE_TABLES names {t}, which is not a v1.0 table whose current file differs")

    # every copy: (source relative to ROOT, destination in the deposit, kind)
    jobs = []
    for name in new_scripts:
        jobs.append((name, script_dest(name), "new script"))
    for name in missing_scripts:
        jobs.append((name, script_dest(name), "missing script"))
    for name in early:
        jobs.append((name, script_dest(name), "early script"))
    for p in changed["scripts"]:
        jobs.append((os.path.basename(p), p, "changed script"))
    for p in changed["figures"]:
        jobs.append((p[len("figures/"):], p, "changed figure"))
    for t in upd_tables:
        jobs.append((t[len("tables/"):], t, "changed table"))
    for t in NEW_TABLES:
        if t not in missing_tables:
            jobs.append((t, "tables/" + t, "new table"))
    for e in NEW_EVENTS:
        if e not in missing_events:
            jobs.append((e, "events/" + e, "new event table"))
    if panel["src"] and not panel["have"]:
        jobs.append((panel["src"], PANEL_DEST, "panel sites"))
    banned = [j[0] for j in jobs if os.path.basename(j[0]) in NOT_IN_PAPER]
    if banned:
        die("internal error: a script of an analysis that is not in the paper is in the copy list: " + ", ".join(banned))
    dests = [j[1] for j in jobs]
    if len(set(dests)) != len(dests):
        die("two files would be written to the same place: " + ", ".join(sorted(d for d in set(dests) if dests.count(d) > 1)))
    for src, dest, kind in jobs:
        if kind in ("new script", "missing script", "early script") and dest in tree:
            die(f"{dest} already exists in v1.0 under another class")
    job_dests = set(dests) | own
    stray = [(code, path) for code, path in stray if path not in job_dests and path.rstrip("/") not in {os.path.dirname(d) for d in job_dests}]

    # ---- gates on what would be copied
    refused, examined = [], 0
    for src, dest, kind in jobs:
        full = os.path.join(ROOT, src)
        examined += 1
        if os.path.islink(full) and not os.path.realpath(full).startswith(ROOT + os.sep):
            refused.append((src, "symlink that points outside the project directory"))
            continue
        if kind in SCRIPT_KINDS:
            if os.path.getsize(full) > 2 * 1024 * 1024:
                refused.append((src, "a script larger than 2 MB (data inside?)"))
            else:
                with open(full, "r", errors="replace") as fh:
                    text = fh.read()
                if re.search(r"(?m)^##fileformat=VCF", text):
                    refused.append((src, "VCF header inside a script"))
                if SECRET.search(text):
                    refused.append((src, "an access token is written inside this script"))
            continue
        if kind == "panel sites":
            n, bad = check_panel(full)
            if n != PANEL_SITES or bad:
                refused.append((src, f"not a plain list of {PANEL_SITES:,} sites: {n:,} site lines, {len(bad)} line(s) with more than a site"))
            continue
        hit = name_refused(src) + name_refused(dest)
        if hit:
            refused.append((src, "name matches the genotype/backup rule " + hit[0]))
            continue
        if kind == "changed figure":
            with open(full, "rb") as fh:
                magic = fh.read(8)
            if not (magic.startswith(b"\x89PNG") or magic.startswith(b"%PDF") or magic.startswith(b"<?xml") or magic.startswith(b"<svg")):
                refused.append((src, "a figure that is not PNG/PDF/SVG"))
            continue
        why, n = screen_text(full)
        if n == 0:
            refused.append((src, "empty file"))
        elif why:
            refused.append((src, "; ".join(why[:3])))

    S = {"tree_n": len(tree), "same": same, "gone": gone, "changed": changed, "new_scripts": new_scripts, "older": older, "odd": odd,
         "missing_required": missing_required, "missing_tables": missing_tables, "missing_events": missing_events,
         "panel": panel, "called": called, "missing_scripts": missing_scripts, "early": early, "unref": unref, "stray": stray, "jobs": jobs, "refused": refused, "examined": examined, "upd_tables": upd_tables}
    if verbose:
        report(S)
    return S


def report(S):
    say(f"\nproject directory : {ROOT}")
    say(f"deposit tree      : {PKG}   ({OLD_TAG} holds {S['tree_n']} files)")
    say(f"v1.0 files compared with their source in the project directory: {S['same']} identical, "
        f"{sum(len(v) for v in S['changed'].values())} differ, {len(S['gone'])} have no source any more")

    def block(title, rows, note=""):
        say(f"\n--- {title}: {len(rows)}" + (f"   {note}" if note else ""))
        for r in rows:
            say("      " + r)

    block("NEW scripts (will be added)", [f"{n}  ->  {script_dest(n)}" for n in S["new_scripts"]])
    block("scripts the manuscript names or that deposited scripts call", [f"{n}: {w}" for n, w in S["called"]])
    block("scripts MISSING from v1.0 (will be added)", [f"{n}  ->  {script_dest(n)}" for n in S["missing_scripts"]])
    block("early driver scripts of the first runs (will be added)", [f"{n}  ->  {script_dest(n)}" for n in S["early"]])
    block("CHANGED scripts (the deposit gets the current file)", S["changed"]["scripts"])
    block("CHANGED figures (the deposit gets the current file)", S["changed"]["figures"])
    block("CHANGED tables", [t + ("   <- will be replaced (UPDATE_TABLES)" if t in S["upd_tables"] else "   <- kept as in v1.0")
                             for t in S["changed"]["tables"]],
          "v1.0 tables are NOT replaced unless you name them in UPDATE_TABLES" if S["changed"]["tables"] else "")
    block("NEW tables", ["tables/" + t for t in NEW_TABLES if t not in S["missing_tables"]])
    ev = [e for e in NEW_EVENTS if e not in S["missing_events"]]
    size = sum(os.path.getsize(os.path.join(ROOT, e)) for e in ev)
    say(f"\n--- NEW event tables of the additional cohorts (Zenodo only): {len(ev)} of {len(NEW_EVENTS)}, {size/1e6:.1f} MB")
    p = S["panel"]
    if p["have"]:
        say(f"\n--- panel of {PANEL_SITES:,} sites: already in v1.0 ({', '.join(p['have'])}); nothing to add")
    elif p["src"]:
        say(f"\n--- panel of {PANEL_SITES:,} sites: {p['src']}  ->  {PANEL_DEST}   (sites only; structure checked)")
    else:
        say(f"\n--- panel of {PANEL_SITES:,} sites: no usable file ({' or '.join(PANEL_SOURCES)}). The manuscript says the panel is in the deposit.")
    for t in p["tried"]:
        say("      looked at " + t)
    if S["older"]:
        block(f"numbered scripts below {MIN_NEW} that are not in v1.0 (NOT added; name them in EXTRA_SCRIPTS to add)", S["older"])
    if S["unref"]:
        block("unnumbered scripts that are NOT added", [n + ("   <- analysis that is not in the paper; never deposited" if n in NOT_IN_PAPER
                                                              else "   <- no deposited script calls it (EXTRA_SCRIPTS to add)") for n in S["unref"][:80]])
    if S["odd"]:
        block("script files with an unexpected name (NOT added)", S["odd"][:40])
    if S["stray"]:
        block(f"files in {os.path.basename(PKG)}/ that are not part of v1.0 and not from this script", [f"{c} {q}" for c, q in S["stray"][:40]])
    if S["gone"]:
        block("v1.0 files whose source is no longer in the project directory (kept as they are)", S["gone"][:40])

    say(f"\n--- gates: {S['examined']} file(s) examined, {len(S['refused'])} refused")
    for src, why in S["refused"]:
        say(f"      REFUSED  {src}: {why}")
    problems = []
    if S["examined"] == 0:
        problems.append("nothing was examined (0 files to add): this is a failure, not a pass")
    if S["refused"]:
        problems.append(f"{len(S['refused'])} file(s) refused by the gates")
    if S["missing_required"]:
        problems.append("required scripts not found in the project directory: " + ", ".join(S["missing_required"]))
    if S["missing_tables"]:
        problems.append("tables not found (run 199 / 200 first): " + ", ".join(S["missing_tables"]))
    if S["missing_events"]:
        problems.append(f"{len(S['missing_events'])} additional-cohort event table(s) not found, e.g. {S['missing_events'][0]}")
    if not S["panel"]["have"] and not S["panel"]["src"]:
        problems.append("no file that is a plain list of the 3,820 panel sites was found")
    st = load_state()
    if S["stray"] and not st.get("built"):
        problems.append(f"{len(S['stray'])} file(s) in the deposit tree do not belong to v1.0 (listed above). Move them out of {PKG} "
                        f"(for example to {ROOT}/deposit_pkg_extra/); do not delete anything you still need")
    S["problems"] = problems
    if problems:
        say("\nNOT READY:")
        for q in problems:
            say("   - " + q)
    else:
        say("\nPLAN OK. Nothing was written.")
    # a published label that was to be looked at in v1.1
    hits = subprocess.run("grep -rl 'slope_0.061' tables 2>/dev/null | head -5", shell=True, cwd=PKG, stdout=subprocess.PIPE).stdout.decode().split()
    if hits:
        say("\nnote: the row label 'slope_0.061' (Table S8a) is still in: " + ", ".join(hits) + "  (not changed by this script)")


# ------------------------------------------------------------------ build
def copy_into_pkg(src, dest):
    d = os.path.join(PKG, dest)
    os.makedirs(os.path.dirname(d), exist_ok=True)
    if os.path.lexists(d):
        os.remove(d)
    shutil.copyfile(os.path.join(ROOT, src), d)          # follows symlinks: the deposit holds real files
    shutil.copystat(os.path.join(ROOT, src), d)


def refresh_env_yml():
    """environment.yml as the environment is now (the Methods give the versions of 20 Nov)."""
    conda = shutil.which("conda") or shutil.which("mamba")
    for cand in ("/data/apps/anaconda3/bin/conda", "/data/apps/anaconda3/condabin/conda"):
        if not conda and os.path.exists(cand):
            conda = cand
    if not conda:
        return "conda not found; environment.yml left as in v1.0"
    r = subprocess.run([conda, "env", "export", "-n", os.environ.get("ENVNAME", "rnaseq_tools")], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    text = r.stdout.decode(errors="replace")
    if r.returncode != 0 or "dependencies:" not in text:
        return "conda env export failed; environment.yml left as in v1.0"
    dst = os.path.join(PKG, "environment.yml")
    old = open(dst).read() if os.path.exists(dst) else ""
    if old == text:
        return "environment.yml unchanged"
    a, b = set(old.splitlines()), set(text.splitlines())
    with open(dst, "w") as fh:
        fh.write(text)
    return f"environment.yml re-exported: {len(b - a)} line(s) new or changed, {len(a - b)} gone"


def build():
    pf = preflight()
    if pf["has_new"]:
        say(f"tag {NEW_TAG} already exists: the tree is built and committed. Nothing to do.")
        return
    S = survey()
    if S["problems"]:
        die("the plan is not ready (see NOT READY above). Nothing was copied.")
    st = load_state()
    if S["stray"]:
        die(f"{PKG} holds {len(S['stray'])} file(s) that are neither v1.0 nor from this script, e.g. {S['stray'][0][1]}")
    confirm(f"Copy {len(S['jobs'])} file(s) into {PKG}? (no commit, nothing leaves the cluster)", "build")
    for src, dest, kind in S["jobs"]:
        copy_into_pkg(src, dest)
    ids = blob_ids([os.path.join(ROOT, s) for s, _, _ in S["jobs"]] + [os.path.join(PKG, d) for _, d, _ in S["jobs"]])
    bad = [d for s, d, _ in S["jobs"] if ids.get(os.path.join(ROOT, s)) != ids.get(os.path.join(PKG, d))]
    if bad or len(ids) != 2 * len(S["jobs"]):
        die(f"{len(bad)} copied file(s) do not match their source: " + ", ".join(bad[:5]))
    env_note = refresh_env_yml()
    st.update({"built": True, "built_at": datetime.datetime.now().isoformat(timespec="seconds"),
               "jobs": S["jobs"], "changed_tables_kept": [t for t in S["changed"]["tables"] if t not in S["upd_tables"]],
               "older_not_added": S["older"], "env_note": env_note})
    save_state(st)
    say(f"\ncopied and verified: {len(S['jobs'])} file(s).   {env_note}")
    say(f"state written to {STATE}")
    say("Look at the tree before going on, for example:   cd " + PKG + " && git status --short | head -80")


# ------------------------------------------------------------------ Zenodo
def token():
    if not os.path.isfile(TOKEN_FILE):
        die(f"{TOKEN_FILE} not found. Make a token at {ZENODO}/account/settings/applications/ (scope deposit:write), "
            f"put it in that file as one line, then: chmod 600 {TOKEN_FILE}")
    if os.stat(TOKEN_FILE).st_mode & 0o077:
        die(f"{TOKEN_FILE} is readable by others. Run: chmod 600 {TOKEN_FILE}")
    t = open(TOKEN_FILE).read().strip()
    if not t:
        die(f"{TOKEN_FILE} is empty (Zenodo answers 'permission denied' to an empty token)")
    return t


RDM = "application/vnd.inveniordm.v1+json"


def api(method, path, body=None, upload=None, auth=True, timeout=120, accept="application/json"):
    """Returns (http status, parsed json or None). Never prints the token."""
    code, js = _api(method, path, body, upload, auth, timeout, accept)
    if code == 406 and accept != "application/json":
        code, js = _api(method, path, body, upload, auth, timeout, "application/json")
    return code, js


def _api(method, path, body, upload, auth, timeout, accept):
    url = path if path.startswith("http") else ZENODO + path
    headers = {"Accept": accept}
    data = None
    if auth:
        headers["Authorization"] = "Bearer " + token()
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    fh = None
    if upload:
        fh = open(upload, "rb")
        data = fh
        headers["Content-Type"] = "application/octet-stream"
        headers["Content-Length"] = str(os.path.getsize(upload))
        timeout = 7200
    req = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            code, raw = r.status, r.read()
    except urllib.error.HTTPError as e:
        code, raw = e.code, e.read()
    except urllib.error.URLError as e:
        die(f"could not reach {url.split('?')[0]}: {e.reason}")
    finally:
        if fh:
            fh.close()
    try:
        js = json.loads(raw.decode()) if raw else None
    except ValueError:
        js = None
    return code, js


def api_fail(what, code, js):
    msg = ""
    if isinstance(js, dict):
        msg = str(js.get("message", ""))[:300]
        if js.get("errors"):
            msg += "  " + json.dumps(js["errors"])[:400]
    die(f"Zenodo: {what} answered HTTP {code}. {msg}\n"
        f"    If this persists, make the new version in the browser instead ({ZENODO}/records/{OLD_RECORD} -> New version),\n"
        f"    copy the reserved DOI and the number at the end of the page address, and run:\n"
        f"        DRAFT_ID=<number> NEW_DOI=<doi> python {os.path.basename(__file__)} draft")


def dig(js, *keys):
    for k in keys:
        if not isinstance(js, dict) or k not in js:
            return None
        js = js[k]
    return js


def draft_files(draft_id):
    code, js = api("GET", f"/api/records/{draft_id}/draft/files")
    if code != 200 or not isinstance(js, dict):
        api_fail("listing the draft's files", code, js)
    ent = js.get("entries") or []
    if isinstance(ent, dict):
        ent = list(ent.values())
    return {e["key"]: e for e in ent}


def draft():
    st = load_state()
    if os.environ.get("DRAFT_ID") and os.environ.get("NEW_DOI"):
        st.update({"draft_id": os.environ["DRAFT_ID"].strip(), "doi": os.environ["NEW_DOI"].strip(), "draft_by_hand": True})
        if not re.match(r"^10\.\d{4,9}/\S+$", st["doi"]) or st["doi"] == OLD_DOI:
            die(f"NEW_DOI={st['doi']} is not a new DOI")
        save_state(st)
        say(f"recorded: draft {st['draft_id']}, DOI {st['doi']} (made by hand)")
        return
    if st.get("draft_id") and st.get("doi"):
        code, js = api("GET", f"/api/records/{st['draft_id']}/draft", accept=RDM)
        if code == 200:
            say(f"draft {st['draft_id']} already exists (DOI {st['doi']}); nothing to do.")
            return
        die(f"the state file names draft {st['draft_id']}, but Zenodo answers HTTP {code} for it. "
            f"If you discarded it, delete 'draft_id' and 'doi' from {STATE} and run `draft` again.")
    concept = st.get("concept_doi")
    if st.get("draft_id"):
        did = st["draft_id"]
        say(f"continuing with the draft made earlier: {did}")
    else:
        confirm(f"Create a new-version DRAFT of Zenodo record {OLD_RECORD} at {ZENODO}? (a draft is private and can be discarded)", "draft")
        code, js = api("GET", f"/api/records/{OLD_RECORD}", auth=False, accept=RDM)
        if code != 200:
            api_fail(f"reading record {OLD_RECORD}", code, js)
        concept = dig(js, "parent", "pids", "doi", "identifier") or (js or {}).get("conceptdoi")
        code, js = api("POST", f"/api/records/{OLD_RECORD}/versions", accept=RDM)
        if code not in (200, 201) or not dig(js, "id"):
            api_fail("creating the new version", code, js)
        did = str(js["id"])
        st.update({"draft_id": did, "concept_doi": concept})
        save_state(st)                                     # saved at once: a second run must not make a second draft
        say(f"draft created: {did}")
    code, js2 = api("POST", f"/api/records/{did}/draft/actions/files-import")
    if code not in (200, 201):
        say(f"   note: linking the files of v1.0 answered HTTP {code}; checking what the draft holds")
    files = draft_files(did)
    ev = files.get(OLD_EVENTS_ZIP)
    if not ev or str(ev.get("checksum", "")).replace("md5:", "") != OLD_EVENTS_MD5:
        die(f"the draft does not hold {OLD_EVENTS_ZIP} with md5 {OLD_EVENTS_MD5} (it holds: {', '.join(sorted(files)) or 'no files'}).\n"
            f"    The 1.7 GB event archive must be carried over, not uploaded again. Open {ZENODO}/uploads/{did} and check;\n"
            f"    the draft is private and can be discarded there.")
    say(f"   files carried over from v1.0: {', '.join(sorted(files))}   ({OLD_EVENTS_ZIP} md5 verified)")
    code, js3 = api("POST", f"/api/records/{did}/draft/pids/doi", accept=RDM)
    doi = dig(js3, "pids", "doi", "identifier")
    if not doi:
        code, js4 = api("GET", f"/api/records/{did}/draft", accept=RDM)
        doi = dig(js4, "pids", "doi", "identifier") or dig(js4, "doi") or dig(js4, "metadata", "prereserve_doi", "doi")
    if not doi or doi == OLD_DOI:
        die(f"no DOI could be reserved for draft {did}. Open {ZENODO}/uploads/{did}, press 'Get a DOI now', then run:\n"
            f"        DRAFT_ID={did} NEW_DOI=<doi> python {os.path.basename(__file__)} draft")
    st["doi"] = doi
    save_state(st)
    say(f"   DOI reserved for v1.1: {doi}" + (f"      (all versions: {concept})" if concept else ""))
    say(f"   the draft: {ZENODO}/uploads/{did}")


# ------------------------------------------------------------------ commit
def numbering_gaps():
    nums = set()
    for p in git("ls-files", "scripts").splitlines():
        m = SCRIPT_RE.match(os.path.basename(p))
        if m:
            nums.add(int(m.group(1)))
    return [n for n in range(min(nums), max(nums) + 1) if n not in nums] if nums else []


def write_docs(st):
    today = datetime.date.today().isoformat()
    jobs = st["jobs"]
    by = lambda k: [d for _, d, kind in jobs if kind == k]
    patches = [d for d in by("new script") if "_patch_" in d]
    missing = sorted(by("missing script"))
    has206 = any(os.path.basename(d).startswith("206_") for d in by("new script"))
    env_new = str(st.get("env_note", "")).startswith("environment.yml re-exported")
    L = [f"# Changes in version {NEW_VERSION}", "",
         f"Version {NEW_VERSION}, {today}. DOI of this version: {st['doi']}. Version 1.0 (27 October 2026) is {OLD_DOI}."]
    if st.get("concept_doi"):
        L.append(f"The DOI {st['concept_doi']} always points to the latest version.")
    L += ["",
          "No result of the main analysis changed between the two versions. Version 1.1 adds what the revised manuscript adds,",
          "and gives the figure scripts and figures with their final wording.", "",
          "## Added", "",
          "**Additional cohorts.** Three small public cohorts with control hearts (Amsterdam PRJNA533243, Naples PRJNA291619,",
          "GSE89714 / PRJNA352990) were analysed under a plan written before any of their results was seen",
          "(Supplementary Information M11, Table S13).", "",
          "- `tables/small_cohorts_REPORT.txt` and `tables/small_cohorts_concordance.tsv`: the results behind Table S13,",
          "  written by `scripts/cluster/199_small_cohorts_phase2.sbatch`.",
          f"- {len(by('new event table'))} event tables `events/<type>_<cohort contrast>.all_events.tsv` (Zenodo only, in",
          f"  `{NEW_EVENTS_ZIP}`): the per-event output of the same statistical script as for the main cohorts.",
          "- rMATS was run by `194_small_cohorts_rmats.sbatch` / `194s_split_rmats.sh`; the screen for shared individuals was",
          "  extended by `198_screen_extension.sbatch`. As for the main screen, the genotypes and the per-pair table of the",
          "  extension are not deposited; the script that regenerates them from the public reads is.", "",
          "**Direction concordance by cohort and event type** (Table S14).", "",
          "- `tables/concordance_by_cohort_and_type.tsv` and `tables/concordance_by_type_REPORT.txt`, written by",
          "  `scripts/cluster/200_concordance_by_cohort_and_type.sh`. The script first reproduces Table 2 exactly and stops if it does not.", ""]
    if by("panel sites"):
        L += [f"**The panel of the identity screen.** `{PANEL_DEST}`: the {PANEL_SITES:,} sites at which genotypes were called.",
              "It lists positions only and holds no genotype of any sample.", ""]
    L += [f"**Scripts new in this version ({len(by('new script'))}).**", ""] + [f"- `{d}`" for d in sorted(by("new script"))] + [""]
    if missing:
        L += [f"**Scripts that version 1.0 should have held ({len(missing)}).** They are named in the manuscript or called by deposited",
              "scripts, and were left out of version 1.0 by mistake: a script whose name contains `genotyp` was excluded by the",
              "repository's own `.gitignore`, and scripts without a number were not collected.", ""]
        L += [f"- `{d}`" for d in missing] + [""]
    early = sorted(by("early script"))
    if early:
        L += [f"**Early driver scripts ({len(early)}).** The unnumbered batch scripts of the first runs in September 2026: rMATS for the",
              "MAGNet comparisons with `--readLength 50`, BAM indexing for the replication cohorts, and the drivers of the first",
              "statistical model (`phase2_diffsplice.py`). The published counts come from the later numbered scripts (125 bp",
              "quantification, `phase2_diffsplice_v2.py`); these scripts are deposited as the record of the 50 bp runs.", ""]
        L += [f"- `{d}`" for d in early] + [""]
    L += ["## Changed", "",
          f"**Scripts ({len(by('changed script'))}).** Scripts that changed since version 1.0. Among them are the figure scripts, which",
          "received the final wording of titles and labels" + (" (the new `*_patch_*` scripts record each change)" if patches else "") + ".",
          "The deposit holds each script as it is now:", ""]
    L += [f"- `{d}`" for d in sorted(by("changed script"))] + [""]
    L += [f"**Figures ({len(by('changed figure'))}).** Regenerated from the same inputs with the new wording; no plotted value changed.",
          "The settings for each figure are in column 5 of `tables/verify_spec.tsv`" + ("; `206_regenerate_all_figures.sh` reads them from there." if has206 else "."),
          "Figure 5 in particular must be built with those settings, or it silently falls back to the 50 bp tables.", ""]
    L += [f"- `{d}`" for d in sorted(by("changed figure"))] + [""]
    if by("changed table"):
        L += ["**Tables replaced.**", ""] + [f"- `{d}`" for d in sorted(by("changed table"))] + [""]
    kept = st.get("changed_tables_kept") or []
    L += ["## Not changed", "",
          "Every table of version 1.0 is deposited unchanged" + (", including the following, whose regenerated copy on the"
          " analysis machine differs from the deposited one:" if kept else "."), ""]
    L += [f"- `{t}`" for t in kept] + ([""] if kept else [])
    L += ["A regeneration check on 15 December 2026 found the three LVEF tables reproduced to better than 1e-9 relative",
          "difference, not bit for bit (floating-point differences after an update of the software environment); no P value",
          "or FDR crossed a threshold." + (" `environment.yml` in this version is the environment as it is now." if env_new else ""), "",
          "## Script numbering", "",
          "Numbers absent from `scripts/`: " + ", ".join(str(n) for n in st.get("gaps", [])) + ".",
          "94, 153 and 154 are explained in the README. Any other absent number was not deposited or was never used.", "",
          "## Still not deposited", "",
          "Genotype calls, the per-pair kinship tables (main screen and extension), per-sample variant tables and",
          "allele-specific counts. See README section 5.", ""]
    with open(os.path.join(PKG, "CHANGES_v1.1.md"), "w") as fh:
        fh.write("\n".join(L))

    readme = os.path.join(PKG, "README.md")
    text = open(readme).read()
    text = text.split("\n\n---\n\n## Version 1.1\n")[0]            # written again on every run, so date and DOI are current
    text = text.rstrip("\n") + ("\n\n---\n\n## Version 1.1\n\n"
        f"This is version {NEW_VERSION} ({today}; DOI {st['doi']}). It adds the additional cohorts, the table of direction\n"
        "concordance by cohort and event type, the scripts written since version 1.0 (numbers 172 and above that were not yet\n"
        "deposited), and the figure scripts and figures with their final wording. No result of the main analysis changed.\n"
        "`CHANGES_v1.1.md` lists every file that was added or replaced. The sections above describe version 1.0 and still apply.\n")
    with open(readme, "w") as fh:
        fh.write(text)

    cff = os.path.join(PKG, "CITATION.cff")
    if os.path.exists(cff):
        t = open(cff).read().replace(OLD_DOI, st["doi"])
        t = re.sub(r"(?m)^(version|date-released):.*\n", "", t)
        if os.environ.get("CITE_EMAIL"):
            t = re.sub(r"(?m)^(\s*email:\s*).*$", lambda m: m.group(1) + os.environ["CITE_EMAIL"], t)
        t = t.rstrip("\n") + f'\nversion: "{NEW_VERSION}"\ndate-released: "{today}"\n'
        with open(cff, "w") as fh:
            fh.write(t)


def write_manifest(st):
    man = os.path.join(PKG, "MANIFEST.tsv")
    old = {}
    if os.path.exists(man):
        with open(man) as fh:
            for line in fh.read().splitlines()[1:]:
                f = line.split("\t")
                if len(f) == 4:
                    old[f[0]] = f
    tracked = [p for p in git("ls-files", "-z").split("\0") if p and p != "MANIFEST.tsv"]
    rows = {}
    for p in tracked:
        full = os.path.join(PKG, p)
        rows[p] = (p, str(os.path.getsize(full)), sha256(full), "yes")
    for p, f in old.items():                               # the event tables of v1.0: rows kept as they were
        if f[3] == "no" and p not in rows:
            rows[p] = tuple(f)
    for _, dest, kind in st["jobs"]:
        if kind == "new event table":
            full = os.path.join(PKG, dest)
            rows[dest] = (dest, str(os.path.getsize(full)), sha256(full), "no")
    with open(man, "w") as fh:
        fh.write("path\tbytes\tsha256\tin_git\n")
        for p in sorted(rows):
            fh.write("\t".join(rows[p]) + "\n")
    return len(rows), sum(1 for r in rows.values() if r[3] == "no")


def commit():
    pf = preflight()
    if pf["has_new"]:
        say(f"tag {NEW_TAG} already exists ({git('rev-parse', NEW_TAG + '^{commit}').strip()[:12]}). Nothing to do.")
        return
    st = load_state()
    if not st.get("built"):
        die("run `build` first")
    if not st.get("doi"):
        die("run `draft` first: the notes of v1.1 carry its DOI")
    if not git("config", "--get", "user.email", check=False).strip():
        die(f"git has no author set in {PKG}. Run there:  git config user.name 'Chureerat Phokaew'; git config user.email <address>")
    tree = v10_tree()
    expected = {d for _, d, kind in st["jobs"] if kind != "new event table"} | {"CHANGES_v1.1.md", "README.md", "CITATION.cff", "MANIFEST.tsv", "environment.yml"}
    pre = [(r[:2], r[3:]) for r in git("status", "--porcelain", "-z").split("\0") if len(r) > 3]
    dirs = {os.path.dirname(d) + "/" for d in expected}
    alien = [q for c, q in pre if q not in expected and q not in dirs and not any(d.startswith(q) for d in expected if q.endswith("/"))]
    if alien:
        die(f"{len(alien)} file(s) in {PKG} are neither v1.0 nor from this script, e.g. {alien[0]}. Nothing was staged or committed.")
    code_dests = [d for _, d, kind in st["jobs"] if kind in SCRIPT_KINDS]
    for i in range(0, len(code_dests), 50):
        git("add", "-f", "--", *code_dests[i:i + 50])     # code is code whatever its name (.gitignore holds *genotyp*)
    git("add", "-A", ".")
    st["gaps"] = numbering_gaps()
    write_docs(st)
    git("add", "-A", ".")
    n_rows, n_events = write_manifest(st)
    git("add", "-A", ".")
    recs = [r for r in git("diff", "--cached", "--name-status", "-z").split("\0") if r != ""]
    staged = list(zip(recs[0::2], recs[1::2]))

    def undo(msg):
        git("reset", "-q")
        die(msg + "\n    The staging was undone; the files are still in the working tree. Nothing was committed.")

    if not staged:
        undo("nothing is staged: 0 changes is a failure, not a pass")
    deleted = [p for s, p in staged if s.startswith("D")]
    if deleted:
        undo("the commit would DELETE v1.0 files: " + ", ".join(deleted[:5]))
    unexpected = [p for s, p in staged if p not in expected]
    if unexpected:
        undo(f"{len(unexpected)} file(s) are staged that this script did not put there: " + ", ".join(unexpected[:8]))
    if any(p.startswith("events/") for s, p in staged):
        undo("event tables are staged for git; they belong to Zenodo only (.gitignore should hold events/)")
    staged_paths = {p for s, p in staged}
    not_staged = sorted(d for _, d, kind in st["jobs"] if kind != "new event table" and d not in staged_paths)
    if not_staged or "CHANGES_v1.1.md" not in staged_paths:
        undo("these files were not accepted by git (ignored by .gitignore, or identical?): " + ", ".join(not_staged[:8] or ["CHANGES_v1.1.md"]))
    # gates over everything that is added or modified, read from the deposit tree itself
    examined, bad = 0, []
    for s, p in staged:
        full = os.path.join(PKG, p)
        examined += 1
        if p.startswith("scripts/") or p in ("README.md", "CHANGES_v1.1.md", "CITATION.cff", "MANIFEST.tsv", "environment.yml"):
            continue
        if p == PANEL_DEST:
            n, b = check_panel(full)
            if n != PANEL_SITES or b:
                bad.append((p, "panel is not a plain site list"))
            continue
        if name_refused(p):
            bad.append((p, "name rule " + name_refused(p)[0]))
        elif not p.startswith("figures/"):
            why, n = screen_text(full)
            if why or n == 0:
                bad.append((p, "; ".join(why[:2]) or "empty"))
    if examined != len(staged) or examined == 0:
        undo("the gate did not examine every staged file")
    if bad:
        undo("the content gate refused: " + "; ".join(f"{p} ({w})" for p, w in bad[:6]))
    legacy = [p for p in tree if not p.startswith("scripts/") and name_refused(p)]
    counts = {}
    for s, p in staged:
        counts[s[0]] = counts.get(s[0], 0) + 1
    say(f"\nstaged: {counts.get('A', 0)} added, {counts.get('M', 0)} modified, 0 deleted; gate examined {examined} file(s), refused 0")
    say(f"MANIFEST.tsv: {n_rows} rows ({n_events} event tables on Zenodo only)")
    say(f"script numbers absent: {', '.join(map(str, st['gaps']))}")
    if legacy:
        say(f"note: {len(legacy)} unchanged v1.0 path(s) match a name rule (already public; not touched): " + ", ".join(legacy[:4]))
    for s, p in staged:
        say(f"   {s}  {p}")
    save_state(st)
    try:
        confirm(f"Commit these {len(staged)} file(s) and tag {NEW_TAG}? (local only; nothing is pushed)", "commit")
    except SystemExit:
        git("reset", "-q")
        raise
    git("commit", "-q", "-m", f"v{NEW_VERSION}: additional cohorts, concordance by cohort and event type, figure wording; no main result changed (DOI {st['doi']})")
    git("tag", "-a", NEW_TAG, "-m", f"Version {NEW_VERSION} ({st['doi']})")
    st["commit"] = git("rev-parse", "HEAD").strip()
    save_state(st)
    say(f"\ncommitted {st['commit'][:12]} and tagged {NEW_TAG}. Files in git now: {len(git('ls-files').splitlines())}")


# ------------------------------------------------------------------ push
def remote_refs():
    out = git("ls-remote", "origin", check=False)
    return {l.split("\t")[1]: l.split("\t")[0] for l in out.splitlines() if "\t" in l}


def push():
    pf = preflight()
    if not pf["has_new"]:
        die("run `commit` first")
    local = git("rev-parse", NEW_TAG + "^{commit}").strip()
    refs = remote_refs()
    tagref = "refs/tags/" + NEW_TAG + "^{}"
    if refs.get(tagref) == local and refs.get("refs/heads/" + pf["branch"]) == local:
        say(f"GitHub already has {NEW_TAG} at {local[:12]}. Nothing to do.")
        return
    confirm(f"Push branch '{pf['branch']}' and tag {NEW_TAG} ({local[:12]}) to {pf['url']}? This makes them PUBLIC.", "push")
    say("git will ask for your GitHub user name and a personal access token (the token is the password).")
    git("push", "origin", pf["branch"], show=True)
    git("push", "origin", NEW_TAG, show=True)
    refs = remote_refs()
    head_ok = refs.get("refs/heads/" + pf["branch"]) == local
    tag_ok = refs.get(tagref) == local
    if not (head_ok and tag_ok):
        b, t = refs.get("refs/heads/" + pf["branch"], "none")[:12], refs.get(tagref, "none")[:12]
        die(f"after the push GitHub shows branch={b} tag={t}, expected {local[:12]} for both")
    say(f"pushed and verified: {pf['branch']} and {NEW_TAG} are at {local[:12]} on GitHub.")


# ------------------------------------------------------------------ upload
def put_file(did, path, name):
    q = urllib.parse.quote(name)
    code, js = api("POST", f"/api/records/{did}/draft/files", body=[{"key": name}])
    if code not in (200, 201):
        api_fail(f"starting the upload of {name}", code, js)
    code, js = api("PUT", f"/api/records/{did}/draft/files/{q}/content", upload=path)
    if code not in (200, 201):
        api_fail(f"uploading {name}", code, js)
    code, js = api("POST", f"/api/records/{did}/draft/files/{q}/commit")
    if code not in (200, 201):
        api_fail(f"completing the upload of {name}", code, js)


def upload():
    pf = preflight()
    st = load_state()
    if not pf["has_new"]:
        die("run `commit` first")
    if not st.get("draft_id"):
        die("run `draft` first")
    did = st["draft_id"]
    local = git("rev-parse", NEW_TAG + "^{commit}").strip()
    if remote_refs().get("refs/tags/" + NEW_TAG + "^{}") != local:
        say(f"note: GitHub does not show {NEW_TAG} at {local[:12]} yet (run `push`); the archive is built from the local tag.")
    code_zip = os.path.join(ROOT, NEW_CODE_ZIP)
    ev_zip = os.path.join(ROOT, NEW_EVENTS_ZIP)
    git("archive", "--format=zip", f"--prefix=cardiac-splicing-dcm-hcm-{NEW_TAG}/", "-o", code_zip, NEW_TAG)
    evs = sorted(d for _, d, kind in st["jobs"] if kind == "new event table")
    if len(evs) != len(NEW_EVENTS):
        die(f"the state lists {len(evs)} additional-cohort event tables, expected {len(NEW_EVENTS)}")
    with zipfile.ZipFile(ev_zip, "w", zipfile.ZIP_DEFLATED, allowZip64=True) as z:
        for d in evs:
            z.write(os.path.join(PKG, d), d)
    with zipfile.ZipFile(code_zip) as z:
        names = z.namelist()
        leak = [n for n in names if (not re.search(r"/scripts/", n)) and name_refused(n) and not n.endswith(".gitignore")]
        has_events = any("/events/" in n for n in names)
        if len(names) < 50 or has_events:
            die(f"{NEW_CODE_ZIP} looks wrong: {len(names)} entries" + (", with event tables inside" if has_events else ""))
        old_tree = v10_tree()
        new_leak = [n for n in leak if n.split("/", 1)[1] not in old_tree]
        if new_leak:
            die("the code archive holds a path that the name rules refuse: " + ", ".join(new_leak[:5]))
    local_md5 = {NEW_CODE_ZIP: md5(code_zip), NEW_EVENTS_ZIP: md5(ev_zip)}
    say(f"{NEW_CODE_ZIP}: {os.path.getsize(code_zip)/1e6:.1f} MB, {len(names)} entries, md5 {local_md5[NEW_CODE_ZIP]}")
    say(f"{NEW_EVENTS_ZIP}: {os.path.getsize(ev_zip)/1e6:.1f} MB, {len(evs)} tables, md5 {local_md5[NEW_EVENTS_ZIP]}")
    confirm(f"Upload both archives to the Zenodo DRAFT {did} and remove {OLD_CODE_ZIP} from it? (the draft stays unpublished)", "upload")
    files = draft_files(did)
    for name, path in ((NEW_CODE_ZIP, code_zip), (NEW_EVENTS_ZIP, ev_zip)):
        have = str(files.get(name, {}).get("checksum", "")).replace("md5:", "")
        if have == local_md5[name]:
            say(f"   {name}: already on the draft with the same md5")
            continue
        if name in files:
            api("DELETE", f"/api/records/{did}/draft/files/{urllib.parse.quote(name)}")
        say(f"   uploading {name} ...")
        put_file(did, path, name)
    if OLD_CODE_ZIP in files:
        code, js = api("DELETE", f"/api/records/{did}/draft/files/{urllib.parse.quote(OLD_CODE_ZIP)}")
        if code not in (200, 204):
            api_fail(f"removing {OLD_CODE_ZIP} from the draft", code, js)
    files = draft_files(did)
    want = {NEW_CODE_ZIP: local_md5[NEW_CODE_ZIP], NEW_EVENTS_ZIP: local_md5[NEW_EVENTS_ZIP], OLD_EVENTS_ZIP: OLD_EVENTS_MD5}
    ok = 0
    say("\nfiles on the draft:")
    for name in sorted(files):
        got = str(files[name].get("checksum", "")).replace("md5:", "")
        mark = "ok" if want.get(name) == got else ("UNEXPECTED FILE" if name not in want else "MD5 DIFFERS")
        ok += mark == "ok"
        say(f"   {name:45s} {got}  {mark}")
    if ok != 3 or len(files) != 3:
        die(f"the draft should hold exactly three files with the expected md5; {ok} of {len(files)} match")
    # version and date (everything else in the form is kept as Zenodo copied it from v1.0)
    code, js = api("GET", f"/api/records/{did}/draft", accept=RDM)
    meta_note = "set Version and Publication date in the form"
    if code == 200 and isinstance(js, dict) and isinstance(js.get("metadata"), dict):
        title0, n0 = js["metadata"].get("title"), len(js["metadata"].get("creators") or [])
        js["metadata"]["version"] = NEW_VERSION
        js["metadata"]["publication_date"] = datetime.date.today().isoformat()
        body = {k: js[k] for k in ("access", "files", "metadata", "pids", "custom_fields") if k in js}
        code, js2 = api("PUT", f"/api/records/{did}/draft", body=body, accept=RDM)
        if code == 200 and dig(js2, "metadata", "title") == title0 and len(dig(js2, "metadata", "creators") or []) == n0:
            meta_note = f"Version {NEW_VERSION} and today's date were set; check them"
    st.update({"uploaded": True, "md5": local_md5})
    save_state(st)
    say(f"\nALL THREE FILES VERIFIED ON THE DRAFT. Nothing is published yet.")
    say(f"""
What is left, in the browser ({ZENODO}/uploads/{did}):
  1. {meta_note}.
  2. In the description, replace the old file name and md5 of the code archive:
         {NEW_CODE_ZIP}   md5 {local_md5[NEW_CODE_ZIP]}
         {NEW_EVENTS_ZIP}   md5 {local_md5[NEW_EVENTS_ZIP]}
         {OLD_EVENTS_ZIP}   md5 {OLD_EVENTS_MD5}   (unchanged from version 1.0)
     and add one sentence: version 1.1 adds three additional cohorts and one table; no main result changed.
  3. Related works: change the GitHub link from tree/{OLD_TAG} to tree/{NEW_TAG}.
  4. Preview, then Publish. Publishing cannot be undone and the files are frozen afterwards.
  5. Check that https://doi.org/{st.get('doi')} opens, then delete the token:   rm {TOKEN_FILE}
Then send me the DOI {st.get('doi')}: the Data Availability statement, reference 38 and the cover letter are updated with it.""")


def status():
    pf = preflight()
    st = load_state()
    say(f"deposit tree {PKG}: branch {pf['branch']}, HEAD {pf['head'][:12]}, {OLD_TAG} {pf['old'][:12]}, {NEW_TAG} {'present' if pf['has_new'] else 'not yet'}")
    say(f"uncommitted changes: {len([l for l in git('status', '--porcelain').splitlines() if l.strip()])}")
    for k in ("built_at", "draft_id", "doi", "concept_doi", "commit", "uploaded", "env_note"):
        say(f"   {k:12s} {st.get(k, '-')}")
    refs = remote_refs()
    b, t = refs.get("refs/heads/" + pf["branch"], "unknown")[:12], refs.get("refs/tags/" + NEW_TAG + "^{}", "not there")[:12]
    say(f"GitHub: branch {b}, {NEW_TAG} {t}")
    if st.get("draft_id") and os.path.isfile(TOKEN_FILE):
        for name, e in sorted(draft_files(st["draft_id"]).items()):
            say(f"   Zenodo draft file: {name}  {e.get('checksum', '')}  {e.get('status', '')}")


def main():
    step = sys.argv[1] if len(sys.argv) > 1 else "plan"
    if not os.path.isdir(ROOT):
        die(f"project directory {ROOT} not found")
    say(f"208_deposit_v1_1.py  step: {step}   {datetime.datetime.now().isoformat(timespec='seconds')}")
    if step == "plan":
        preflight()
        S = survey()
        sys.exit(1 if S["problems"] else 0)
    elif step == "build":
        build()
    elif step == "draft":
        draft()
    elif step == "commit":
        commit()
    elif step == "push":
        push()
    elif step == "upload":
        upload()
    elif step == "status":
        status()
    elif step == "all":
        for f in (build, draft, commit, push, upload):
            say(f"\n==================== {f.__name__} ====================")
            f()
    else:
        die(f"unknown step '{step}'. Steps: plan, build, draft, commit, push, upload, status, all")


if __name__ == "__main__":
    main()
