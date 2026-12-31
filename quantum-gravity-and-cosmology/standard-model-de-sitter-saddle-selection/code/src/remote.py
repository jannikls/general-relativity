"""Portable SSH replay. Hosts and the remote Lean library path are supplied by the reader."""
import base64, hashlib, os, pathlib, re, shlex, subprocess, sys, tempfile
if not __debug__:
    raise RuntimeError("Run without -O")
sys.dont_write_bytecode=True
src=pathlib.Path(__file__).resolve().parent
def run(host,files,job,out,cap=False):
    if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_@.-]*',host):
        raise ValueError('Expected an SSH alias')
    stage=''
    for name,data in files.items():
        assert re.fullmatch(r'[A-Za-z0-9]+\.[a-z]+',name)
        stage+=f"echo {base64.b64encode(data).decode()} | base64 -d > {name}\n"
        stage+=f'echo "{hashlib.sha256(data).hexdigest()}  {name}" | sha256sum -c - >/dev/null\n'
    script="""set -euo pipefail
umask 077
dir=$(mktemp -d /tmp/saddles.XXXXXXXXXX)
cleanup() {
  [[ "$dir" == /tmp/saddles.?????????? ]] || exit 98
  cd /
  rm -rf -- "$dir"
  test ! -e "$dir" || exit 99
  echo "removed $dir"
}
trap cleanup EXIT
trap 'exit 130' INT TERM HUP
cd "$dir"
export TMPDIR="$dir" TMP="$dir" TEMP="$dir"
echo "scratch $dir"
"""+stage+'(\n'+job+'\n)\n'
    cmd='bash -s'
    if cap:
        cmd='systemd-run --quiet --scope -p MemoryMax=2G -p MemorySwapMax=0 env REQUIRE_CAP=2147483648 '+cmd
    ssh=['ssh','-oBatchMode=yes','-oUpdateHostKeys=no','-oConnectTimeout=12',host]
    p=subprocess.run(ssh+[cmd],input=script.encode(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    out.write_bytes(p.stdout)
    text=out.read_text()
    d,=re.findall(r'^scratch (/tmp/saddles\.\w{10})$',text,re.M)
    subprocess.run(ssh+['test ! -e '+d],check=True)
    if p.returncode or not text.endswith('removed '+d+'\n'):
        raise RuntimeError(text[-2400:])
    return text.split('scratch '+d+'\n')[1].split('removed '+d+'\n')[0]
def live():
    from mutants import tests
    with tempfile.TemporaryDirectory(prefix='saddles-live-') as name:
        dest=pathlib.Path(name)
        data=(src/'Cert.lean').read_text()
        files={'Cert.lean':data.encode()}
        for i,(a,b) in enumerate(tests):
            assert data.count(a)==1
            files[f'Case{i:02}.lean']=data.replace(a,b).encode()
        job='base='+shlex.quote(os.environ['LEAN_PACKAGES'])+'\n'
        job+='export PATH='+shlex.quote(os.environ['LEAN_BIN'])+':$PATH\n'
        job+="""export LEAN_PATH=$(printf '%s:' "$base"/*/.lake/build/lib/lean)
lean --version | grep 'version 4.37.1,' | grep 6be762c4573d467cf3159beda61a8e74cc269a36
git -C "$base"/mathlib rev-parse HEAD | grep '^58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf$'
sha256sum Cert.lean
lean -j2 -o Cert.olean Cert.lean
echo LEAN_OK
for i in Case*.lean; do
 sha256sum "$i"
 if lean -j2 "$i" >out 2>&1; then exit 1; else [ $? = 1 ]; fi
 grep -E "^$i:[0-9]+:[0-9]+: error:" out
 if grep -Ei 'heartbeat|unknown identifier|unexpected token|out of memory|panic|timeout|interrupted' out; then exit 1; fi
 echo rejected
done
"""
        ll=run(os.environ['LEAN_HOST'],files,job,dest/'lean.log')
        job='exec 2>&1\nsha256sum cert.cpp\n'+(src/'build.sh').read_text()
        ar=run(os.environ['ARB_HOST'],{'cert.cpp':(src/'cert.cpp').read_bytes()},job,dest/'arb.log',True)
        return ll,ar
if __name__=='__main__':
    subprocess.run([sys.executable,'-B',str(src.parent/'verify.py'),'--live'],check=True)
