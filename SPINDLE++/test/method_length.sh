#!/bin/sh
# Every function defined in the module's .C files: at most 30 lines of code
# and 40 lines in all, comments included.  Lists the offenders and fails.
cd "$(dirname "$0")/.." || exit 2
python3 - <<'PYEOF'
import re,glob,sys
bad=[]; n=0
for f in sorted(glob.glob('Main/*.C')+glob.glob('Tools/*.C')+
                glob.glob('Formation/*.C')+glob.glob('Decays/*.C')):
    raw=open(f).read().split('\n'); src=[]
    #! a header split over two lines -- "bool Class::" then "Name(", or a
    #! return type alone then "Class::Name(" -- is joined, keeping the count
    for l in raw:
        if src and (src[-1].rstrip().endswith('::') or
                    (re.match(r'^[A-Za-z_][\w:<>,\s\*&]*$',src[-1]) and not src[-1].strip().endswith(';')
                     and re.match(r'^[A-Za-z_]\w*::~?\w+\s*\(',l))):
            sep='' if src[-1].rstrip().endswith('::') else ' '
            src[-1]=src[-1].rstrip()+sep+l.lstrip(); src.append(''); continue
        src.append(l)
    i=0
    while i<len(src):
        m=re.match(r'^[A-Za-z_][\w:<>,\s\*&~]*?\b(\w+::~?\w+|\w+::operator[^\s(]*)\s*\(',src[i])
        if m and not src[i].rstrip().endswith(';'):
            j=i; d=0; st=False
            while j<len(src):
                d+=src[j].count('{')-src[j].count('}')
                if '{' in src[j]: st=True
                if st and d<=0: break
                j+=1
            body=src[i:j+1]; n+=1
            code=[x for x in body if x.strip() and not re.match(r'^\s*(//|/\*|\*)',x)]
            if len(code)>30 or len(body)>40:
                bad.append(f"  {f}:{i+1} {m.group(1)}: {len(code)} code, {len(body)} total")
            i=j+1
        else: i+=1
for b in bad: print(b)
print(f"  method length: {n} functions, {len(bad)} over 30 code or 40 total lines")
sys.exit(1 if bad else 0)
PYEOF
