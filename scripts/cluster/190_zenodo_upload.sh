#!/bin/bash
# 190_zenodo_upload.sh -- upload one file into the Zenodo draft, surviving a dropped SSH session.
#
#   bash 190_zenodo_upload.sh cardiac-splicing-dcm-hcm-v1.0.zip     # start (detached, nohup)
#   bash 190_zenodo_upload.sh --status                              # check later, any session
#
# Needs ~/.zenodo_token (one line, the personal access token with deposit:write +
# deposit:actions). Every new login starts with an EMPTY $ZT; this script always reads
# the token from the file, so it does not matter which session you are in.
# Writes zenodo_upload_<file>.json / .err / .pid in the project root.

ROOT=/data/project/chureeratp/RNA/HEART
DEP=23681815
cd "$ROOT" || exit 2

if [ "$1" = "--status" ]; then
  for j in zenodo_upload_*.json; do
    [ -f "$j" ] || { echo "no uploads started"; exit 0; }
    f=${j#zenodo_upload_}; f=${f%.json}
    pid=$(cat "zenodo_upload_$f.pid" 2>/dev/null)
    if [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null; then
      echo "$f : STILL UPLOADING (pid $pid, $(stat -c %s "$f") bytes to send)"
    else
      echo "$f : finished. Zenodo says:"
      python3 - "$j" "$f" <<'PY'
import json, sys, hashlib
try:
    d = json.load(open(sys.argv[1]))
except Exception as e:
    print("   no JSON reply:", open(sys.argv[1]).read()[:300] or "(empty)"); sys.exit(0)
if "key" not in d:
    print("   REFUSED:", d.get("message") or d); sys.exit(0)
h = hashlib.md5()
with open(sys.argv[2], "rb") as fh:
    for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
ok = d["checksum"] == "md5:" + h.hexdigest()
print(f"   {d['key']}  size {d['size']:,}  {d['checksum']}   local md5:{h.hexdigest()}  -> {'MATCH' if ok else 'MISMATCH'}")
PY
      [ -s "zenodo_upload_$f.err" ] && { echo "   stderr:"; sed 's/^/   /' "zenodo_upload_$f.err"; }
    fi
  done
  exit 0
fi

F=$1
[ -f "$F" ] || { echo "[fail] no such file: $F"; exit 2; }
[ -f ~/.zenodo_token ] || { echo "[fail] ~/.zenodo_token missing. Make a token on zenodo.org (Applications -> New token,"
                            echo "       scopes deposit:write + deposit:actions), then: vi ~/.zenodo_token ; chmod 600 ~/.zenodo_token"; exit 2; }
ZT=$(tr -d '[:space:]' < ~/.zenodo_token)
[ ${#ZT} -ge 40 ] || { echo "[fail] token in ~/.zenodo_token is ${#ZT} characters; expected ~60. Re-paste it."; exit 2; }

# the bucket URL, fetched fresh so the token is proven to work before 58 MB go out
BUCKET=$(curl -s --max-time 30 -H "Authorization: Bearer $ZT" "https://zenodo.org/api/deposit/depositions/$DEP" \
         | python3 -c 'import sys,json; d=json.load(sys.stdin); print(d.get("links",{}).get("bucket") or "ERR:"+str(d.get("message")))')
case "$BUCKET" in
  https://zenodo.org/api/files/*) echo "bucket: $BUCKET" ;;
  *) echo "[fail] token or record problem: $BUCKET"; exit 2 ;;
esac

nohup curl -s -H "Authorization: Bearer $ZT" --upload-file "$F" "$BUCKET/$F" \
  > "zenodo_upload_$F.json" 2> "zenodo_upload_$F.err" &
echo $! > "zenodo_upload_$F.pid"
echo "started: $F  ($(stat -c %s "$F") bytes), pid $(cat "zenodo_upload_$F.pid")"
echo "you may log out. Later:  bash 190_zenodo_upload.sh --status"
