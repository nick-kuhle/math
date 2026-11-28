#!/usr/bin/env python3
"""
Cube Hunt node client — contribute CPU to x^3+y^3+z^3 = k.

Join the hunt:
  1. git clone https://github.com/nick-kuhle/math && cd math/cubes
  2. python3 client/node.py                # runs tasks forever (Ctrl-C to stop)

That's it. The client builds the search kernel (needs gcc), picks work
deterministically from tasks/open.txt, checkpoints locally, and writes results
to results/ on disk.  If you also want your results auto-uploaded to GitHub
(so they count toward the public coverage record), create a fine-grained PAT
(Issues: Read & Write on nick-kuhle/math) and run:

  GITHUB_TOKEN=github_pat_... python3 client/node.py --submit

Verification model (see report/VALIDATION.md):
  * every hit is re-verified centrally with independent bigint arithmetic before
    publication; a random sample of tasks is silently re-run and compared;
  * manifests carry counters so hardware faults are detectable.
"""
import argparse, hashlib, json, os, platform, random, subprocess, sys, time, urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASKS_FILE = os.path.join(ROOT, "tasks", "open.txt")
DONE_FILE = os.path.join(ROOT, "results", "done.txt")
STATE_DIR = os.path.join(ROOT, "client", ".state")
BIN = os.path.join(STATE_DIR, "cubes_search")
RESULTS_DIR = os.path.join(ROOT, "results")
REPO_RAW = "https://raw.githubusercontent.com/nick-kuhle/math/main/cubes"
REPO_API = "https://api.github.com/repos/nick-kuhle/math"


def log(msg):
    print(f"[node {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def node_id():
    os.makedirs(STATE_DIR, exist_ok=True)
    p = os.path.join(STATE_DIR, "node_id")
    if os.path.exists(p):
        return open(p).read().strip()
    nid = hashlib.sha256(f"{platform.node()}-{time.time()}-{random.random()}".encode()).hexdigest()[:12]
    open(p, "w").write(nid)
    return nid


def build_kernel():
    src = os.path.join(ROOT, "src", "cubes_search.c")
    if os.path.exists(BIN) and os.path.getmtime(BIN) >= os.path.getmtime(src):
        return
    log("building kernel (gcc -O2) ...")
    r = subprocess.run(["gcc", "-O2", "-o", BIN, src, "-lm", "-lpthread"], capture_output=True, text=True)
    if r.returncode != 0:
        log("BUILD FAILED:\n" + r.stderr)
        sys.exit(1)


def load_tasks():
    """tasks/open.txt: one JSON per line {id, k, dlo, dhi, rlo, rhi}.
    Prefers the live GitHub version; falls back to the local copy."""
    txt = None
    try:
        with urllib.request.urlopen(REPO_RAW + "/tasks/open.txt", timeout=20) as f:
            txt = f.read().decode()
    except Exception:
        pass
    if txt is None:
        txt = open(TASKS_FILE).read()
    return [json.loads(l) for l in txt.splitlines() if l.strip()]


def load_done():
    done = set()
    if os.path.exists(DONE_FILE):
        for l in open(DONE_FILE):
            l = l.strip()
            if l: done.add(l.split()[0])
    try:
        with urllib.request.urlopen(REPO_RAW + "/results/done.txt", timeout=20) as f:
            for l in f.read().decode().splitlines():
                l = l.strip()
                if l: done.add(l.split()[0])
    except Exception:
        pass
    return done


def pick_task(nid, tasks, done):
    """Rendezvous hashing: each node deterministically gets its own best-scoring
    open task.  Collisions between nodes are rare and are free replication."""
    best, best_score = None, None
    for t in tasks:
        if t["id"] in done:
            continue
        score = hashlib.sha256(f"{nid}:{t['id']}".encode()).hexdigest()
        if best_score is None or score < best_score:
            best, best_score = t, score
    return best


def run_task(task, nid):
    tid = task["id"]
    outdir = os.path.join(RESULTS_DIR, "work", f"{nid}-{tid}")
    os.makedirs(outdir, exist_ok=True)
    log(f"task {tid}: k={task['k']} d=[{task['dlo']}, {task['dhi']}] R=[{task['rlo']}, {task['rhi']}]")
    t0 = time.time()
    cmd = [BIN, "--k", str(task["k"]), "--dlo", str(task["dlo"]), "--dhi", str(task["dhi"]),
           "--rlo", str(task["rlo"]), "--rhi", str(task["rhi"]), "--outdir", outdir,
           "--block", "200000"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.time() - t0
    if r.returncode != 0:
        log(f"task {tid} FAILED:\n{r.stderr[-2000:]}")
        return None
    mf = os.path.join(outdir, "manifest.json")
    if not os.path.exists(mf):
        log(f"task {tid}: no manifest produced"); return None
    manifest = json.load(open(mf))
    manifest["task"] = tid
    manifest["node"] = nid
    manifest["hostname"] = platform.node()
    json.dump(manifest, open(mf, "w"))
    hits = []
    hp = os.path.join(outdir, "hits.jsonl")
    if os.path.exists(hp):
        hits = [json.loads(l) for l in open(hp) if l.strip()]
    log(f"task {tid} done in {wall:.0f}s: d={manifest.get('d_scanned')} "
        f"pts={manifest.get('points')} exact={manifest.get('exact_tests')} HITS={len(hits)}")
    return manifest


def submit_result(nid, manifest):
    tok = os.environ.get("GITHUB_TOKEN", "")
    if not tok:
        return False
    body = json.dumps(manifest, indent=1)
    # find (or create) this node's tracking issue
    req = urllib.request.Request(
        f"{REPO_API}/issues?labels=node&per_page=100",
        headers={"Authorization": f"Bearer {tok}", "Accept": "application/vnd.github+json"})
    issues = json.load(urllib.request.urlopen(req, timeout=20))
    issue_no = None
    for it in issues:
        if it["title"] == f"node {nid}":
            issue_no = it["number"]; break
    if issue_no is None:
        data = json.dumps({"title": f"node {nid}",
                           "body": f"Automated node `{nid}` ({platform.node()}, {platform.system()})."}).encode()
        req = urllib.request.Request(REPO_API + "/issues", data=data, method="POST",
            headers={"Authorization": f"Bearer {tok}", "Accept": "application/vnd.github+json"})
        issue_no = json.load(urllib.request.urlopen(req, timeout=20))["number"]
    data = json.dumps({"body": "```json\n" + body + "\n```"}).encode()
    req = urllib.request.Request(f"{REPO_API}/issues/{issue_no}/comments", data=data, method="POST",
        headers={"Authorization": f"Bearer {tok}", "Accept": "application/vnd.github+json"})
    urllib.request.urlopen(req, timeout=20)
    return True


def main():
    ap = argparse.ArgumentParser(description="Cube Hunt node client")
    ap.add_argument("--once", action="store_true", help="run exactly one task and exit")
    ap.add_argument("--submit", action="store_true", help="upload manifests to GitHub (needs GITHUB_TOKEN)")
    args = ap.parse_args()
    nid = node_id()
    log(f"node id {nid} on {platform.node()} ({platform.system()} {platform.machine()})")
    build_kernel()
    while True:
        tasks = load_tasks()
        done = load_done()
        task = pick_task(nid, tasks, done)
        if task is None:
            log("no open tasks left — thank you! (await new region from the coordinator)")
            return
        mf = run_task(task, nid)
        if mf:
            if args.submit:
                try:
                    ok = submit_result(nid, mf)
                    log("result uploaded to GitHub" if ok else "no GITHUB_TOKEN — result kept locally only")
                except Exception as e:
                    log(f"upload failed ({e}) — result kept locally; please open an issue with it")
            # append to local done list
            with open(DONE_FILE, "a") as f:
                f.write(f"{task['id']} {nid} {int(time.time())}\n")
        if args.once:
            return
        time.sleep(2)


if __name__ == "__main__":
    main()
