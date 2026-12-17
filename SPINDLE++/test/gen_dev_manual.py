import re,glob,os,json

def esc(t):
    t=t.replace('\\','\\textbackslash{}')
    for c in '&%$#_{}': t=t.replace(c,'\\'+c)
    t=t.replace('^','\\^{}').replace('~','\\~{}')
    return t

def clean(c):
    """doc comment -> plain text"""
    c=re.sub(r'^\s*/\*!','',c); c=re.sub(r'\*/\s*$','',c)
    out=[]
    for ln in c.split('\n'):
        ln=re.sub(r'^\s*\*\s?','',ln); ln=re.sub(r'^\s*//!\s?','',ln)
        out.append(ln.strip())
    t=' '.join(x for x in out)
    return re.sub(r'\s+',' ',t).strip()

def doc_above(src,pos):
    """the /*! */ or //! run immediately above pos"""
    pre=src.rfind('\n',0,pos)+1
    lines=[]
    while True:
        prev=src.rfind('\n',0,pre-1)
        if prev<0: break
        ln=src[prev+1:pre-1]
        st=ln.strip()
        if st.endswith('*/'):
            op=src.rfind('/*!',0,prev)
            if op<0: break
            lines.insert(0,src[op:pre-1]); pre=src.rfind('\n',0,op)+1; continue
        if st.startswith('//!'):
            lines.insert(0,st); pre=prev+1; continue
        break
    return clean('\n'.join(lines)) if lines else ''

METH=re.compile(r'^\s*(?:static\s+|virtual\s+|inline\s+)*'
                r'([A-Za-z_][\w:<>,\* &]*?)\s+'
                r'([A-Za-z_]\w*|operator\(\)|operator\[\])\s*\(([^;{]*)\)\s*(const)?\s*(?:=\s*0\s*)?[;{]',
                re.M)

SKIP_NS=('SPINDLE','ATOOLS','std','PHASIC')
def blank_comments(src):
    """src with every comment and string replaced by spaces, newlines kept,
    so positions in it are positions in src"""
    out=list(src); i=0; n=len(src)
    while i<n:
        if src.startswith('//',i):
            j=src.find('\n',i); j=n if j<0 else j
        elif src.startswith('/*',i):
            j=src.find('*/',i+2); j=n if j<0 else j+2
        elif src[i]=='"':
            j=i+1
            while j<n and src[j]!='"':
                j+=2 if src[j]=='\\' else 1
            j=min(j+1,n)
        else:
            i+=1; continue
        for k in range(i,j):
            if out[k]!='\n': out[k]=' '
        i=j
    return ''.join(out)
def top_level(body,pos):
    """whether pos lies at the outermost brace level of body"""
    d=0
    for c in body[:pos]:
        if c=='{': d+=1
        elif c=='}': d-=1
    return d==1
def parse(path):
    """the classes and the namespaces of functions in one header"""
    src=open(path).read()
    code=blank_comments(src)
    res=[]
    #! a class with base classes too: class X : public Y {
    for m in re.finditer(r'\b(?:class|namespace)\s+([A-Za-z_]\w*)\s*(?::[^{;]*)?\{',code):
        name=m.group(1)
        if name in SKIP_NS: continue
        # body by brace match
        i=code.index('{',m.start()); d=0; k=i
        while k<len(code):
            if code[k]=='{': d+=1
            elif code[k]=='}':
                d-=1
                if d==0: break
            k+=1
        body=src[i:k]; bcode=code[i:k]
        cdoc=doc_above(src,m.start())
        meths=[]
        for mm in METH.finditer(bcode):
            #! the declaration starts at its return type: the match's leading
            #! whitespace can reach back over a blanked comment
            if not top_level(bcode,mm.start(1)): continue
            ret,nm,args=mm.group(1).strip(),mm.group(2),mm.group(3)
            if ret in ('return','else','if','while','for'): continue
            if nm in ('if','for','while','switch','return'): continue
            args=re.sub(r'\s+',' ',args).strip()
            meths.append((ret,nm,args,doc_above(body,mm.start(1))))
        res.append((name,cdoc,meths,path))
    return res

STAGE={'Singlet_Former':'formation','Parton_Translator':'formation',
       'Singlet_Mass_Shifter':'massification','Mass_Shifter':'massification',
       'Cluster_Formation':'clusters','Gluon_Decayer':'clusters',
       'Cluster_Emission':'clusters',
       'Gluon_Splitter':'clusters','Gluon_Splitting_Function':'clusters',
       'Splitting_Kinematics':'clusters','Cluster_Spin':'clusters',
       'Cluster_Dumper':'clusters',
       'Cluster_To_Hadron_Cluster':'decays','Cluster_Decays':'decays','Cluster_To_Hadrons':'decays',
       'Decay_Draw':'decays',
       'Spindle':'driver'}
allc=[]
for d in ('Main','Formation','Decays','Tools'):
    for f in sorted(glob.glob(d+'/*.H')):
        allc += parse(f)
#! ---------------------------------------------------------------------
#! the manual: one section per class or namespace, and the coverage table
#! ---------------------------------------------------------------------
def render(name,cdoc,meths,path):
    L=['\\subsection{%s}'%esc(name),'\\label{cls:%s}'%name.replace('_',''),
       '\\textit{%s}\\\\[2pt]'%esc(path)]
    if cdoc: L.append(esc(cdoc)); L.append('')
    if meths: L.append('\\begin{methodlist}')
    for ret,nm,args,doc in meths:
        lab=nm.replace('operator()','operator')
        L.append('\\item[\\code{%s}] \\code{%s}\\\\'%(esc(lab),esc('%s %s(%s)'%(ret,nm,args))))
        L.append(esc(doc) if doc else '\\textit{(no description in the header)}')
    if meths: L.append('\\end{methodlist}')
    #! every section ends the same way, whatever its last part
    return '\n'.join(L).rstrip('\n')+'\n'
def sections(tex):
    out={}
    for m in re.finditer(r'\\subsection\{([^}]*)\}\n\\label\{cls:',tex):
        st=m.start()
        cands=[x for x in (tex.find('\n\\subsection{',st+1),tex.find('\n\\section{',st+1),tex.find('\n\\end{document}',st+1)) if x>0]
        e=min(cands)+1 if cands else len(tex)
        while tex[e-2:e]=='\n\n': e-=1
        out[m.group(1).replace('\\_','_')]=(st,e)
    return out

STAGES={'Parton_Translator':'singlets','Singlet_Former':'singlets',
 'Mass_Shifter':'massification','Singlet_Mass_Shifter':'massification',
 'Recoil_Donors':'massification',
 'Gluon_Decayer':'clusters',
 'Cluster_Emission':'clusters',
 'Gluon_Splitter':'clusters',
 'Gluon_Splitting_Function':'clusters','Splitting_Kinematics':'clusters',
 'Cluster_Spin':'clusters','Pair_Spin':'clusters','Pair_Kernel':'clusters',
 'Emission_Polarisation':'clusters',
 'Cluster_To_Hadron_Cluster':'decays','Cluster_Decays':'decays','Decay_Draw':'decays',
 'Cluster_To_Hadrons':'decays','Isospin':'decays'}
COVERAGE=r"""\section{Documentation coverage}
\label{sec:coverage}
\label{sec:cov}
Of %d functions declared across %d classes and namespaces, %d carry a doc comment in the
header and %d do not.  Those appear above marked, and the table lists where the gaps are,
worst first: an undocumented function is not necessarily wrong, but its intent is not
written down.
\begin{center}\small\begin{tabular}{lrrl}
\textbf{class} & \textbf{undoc.} & \textbf{of} & \textbf{stage}\\\hline
%s
\end{tabular}\end{center}"""
def coverage():
    rows=[]; tot=und=ncls=0
    for name,cdoc,meths,path in allc:
        if not meths: continue
        ncls+=1; u=sum(1 for m in meths if not m[3]); tot+=len(meths); und+=u
        if u: rows.append((u,len(meths),name))
    rows.sort(key=lambda r:(-r[0],r[2]))
    tab='\n'.join(r'\code{%s} & %d & %d & %s\\' % (n.replace('_',r'\_'),u,m,STAGES.get(n,'support'))
                  for u,m,n in rows)
    return COVERAGE % (tot,ncls,tot-und,und,tab)
def updated(tex):
    """tex with every class reference section and the coverage table regenerated"""
    d={n:(n,c,m,p) for n,c,m,p in allc}
    for name in list(sections(tex)):
        if name in d:
            a,b=sections(tex)[name]; tex=tex[:a]+render(*d[name])+tex[b:]
    a=tex.index(r'\section{Documentation coverage}')
    b=tex.index(r'\end{tabular}\end{center}',a)+len(r'\end{tabular}\end{center}')
    return tex[:a]+coverage()+tex[b:]

#! a class or namespace the manual has no section for is reported: a new one
#! needs its place in the reference chosen by hand, once
import sys
MAN='SPINDLE++/spindle_dev_manual.tex' if os.path.exists('SPINDLE++/spindle_dev_manual.tex') else 'spindle_dev_manual.tex'
tex=open(MAN).read()
new=updated(tex)
missing=[n for n,c,m,p in allc if m and n not in sections(new)]
if '--write' in sys.argv:
    open(MAN,'w').write(new)
    print("  wrote the class reference: %d classes and namespaces, %d functions"
          % (len(allc),sum(len(m) for _,_,m,_ in allc)))
elif new!=tex:
    print("  the manual's class reference is STALE: run python3 test/gen_dev_manual.py --write")
    sys.exit(1)
else:
    print("  ok  the manual's class reference is up to date")
if missing:
    print("  no section in the manual for:",", ".join(missing)); sys.exit(1)
