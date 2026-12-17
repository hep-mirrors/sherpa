"""
GENERATE the appendix parameter table of spindle_algorithms.tex from
Hadronisation_Parameters.C.

The table is generated so it cannot drift from the code: the registrations
are the one source of the keys and their defaults.

    python3 gen_param_table.py            print the table body
    python3 gen_param_table.py --write    splice it into the note

check_settings.sh runs this and fails if the note is out of date.
"""
import re, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(HERE, '..', 'Tools', 'Hadronisation_Parameters.C')
TEX  = os.path.join(HERE, '..', 'spindle_algorithms.tex')
BEG  = '% BEGIN GENERATED PARAMETER TABLE -- edit gen_param_table.py, not this\n'
END  = '% END GENERATED PARAMETER TABLE\n'

def esc(s): return s.replace('_', r'\_')

def source():
    """
    The registrations, with every RegChoice call joined onto one line: its
    value names follow the tag in braces and usually wrap.
    """
    src = open(SRC).read()
    #! a table of rows {"key","TAG",default} becomes one registration per row
    def table(m):
        kind = 'RegParam' if m.group(1)=='Param_Row' else 'RegSwitch'
        rows = re.findall(r'\{"([a-z_0-9]+)","([A-Z_0-9]+)",([^}]*)\}', m.group(2))
        return '\n'.join('  %s("%s","%s",%s);' % (kind,k,t,d.strip()) for k,t,d in rows)
    src = re.sub(r'for \(const (Param_Row|Switch_Row) & p : std::vector<\w+>\{(.*?)\}\) Reg\w+\([^;]*;',
                 table, src, flags=re.S)
    return re.sub(r'RegChoice\((.*?)\);',
                  lambda m: 'RegChoice(' + ' '.join(m.group(1).split()) + ');',
                  src, flags=re.S)

CHOICE = re.compile(r'RegChoice\("([a-z_0-9]+)","([A-Z_0-9]+)",\s*\{([^}]*)\}\)')

def names(body):
    return [x.strip().strip('"') for x in body.split(',') if x.strip()]

def choice_values(n):
    """0 is the default and is named first; the rest follow by number"""
    return ('$0$ (' + r'\code{' + esc(n[0]) + '})' +
            ''.join('; $' + str(i) + r'$ \code{' + esc(v) + '}'
                    for i, v in enumerate(n) if i > 0))

def rows():
    src = source()
    out, section = [], None
    for line in src.split('\n'):
        m = re.search(r'// --- (.*?) -+$', line)
        if m:
            section = m.group(1).strip()
        c = CHOICE.search(line)
        if c:
            key, tag, body = c.groups()
            out.append((section, key, tag, '$0$ (' + r'\code{' + esc(names(body)[0]) + '})'))
            continue
        m = re.search(r'Reg(Switch|Option|Param)\("([a-z_0-9]+)","([A-Z_0-9]+)",([^)]*)\)', line)
        if not m:
            continue
        kind, key, tag, dflt = m.groups()
        dflt = dflt.strip()
        if kind == 'Switch':
            d = 'on' if dflt == 'true' else 'off'
        else:
            d = '$' + dflt.rstrip('.') + '$'
        out.append((section, key, tag, d))
    return out

def table():
    L, cur = [], None
    for sec, key, tag, d in rows():
        if sec != cur:
            cur = sec
            L.append(r'\midrule' if L else '')
            L.append(r'\multicolumn{3}{l}{\emph{' + esc(cur) + r'}}\\')
        L.append(f'\\code{{{esc(key)}}} & \\code{{{esc(tag)}}} & {d}\\\\')
    return '\n'.join(x for x in L if x) + '\n'


OBEG = '% BEGIN GENERATED OPTION TABLE -- edit gen_param_table.py, not this\n'
OEND = '% END GENERATED OPTION TABLE\n'

def options():
    """
    Which options exist, and their defaults.  A RegChoice option names its
    values where it is registered, so for those the table lists them all,
    0 the default; plain RegOption keys are numbers and show their default.

    For the plain ones, values only.  Their meaning is not harvested from the
    doc comments above the registrations: those are prose blocks covering
    several keys, and the registrations do not follow the comment order, so
    adjacency does not map a comment to a key.

    So it reports what it can verify.  Emitting "values not documented" for a
    key whose values are documented three lines further up would be worse than
    silence: a generated table that is confidently wrong is harder to
    disbelieve than a hand-written one.
    """
    src = source()
    out = []
    for line in src.split('\n'):
        c = CHOICE.search(line)
        if c:
            key, tag, body = c.groups()
            out.append((key, tag, choice_values(names(body))))
            continue
        m = re.search(r'RegOption\("([a-z_0-9]+)","([A-Z_0-9]+)",(-?[0-9]+)\)', line)
        if m:
            key, tag, d = m.groups()
            out.append((key, tag, '$' + d + '$'))
    return out

def option_table():
    L = []
    for key, tag, dflt in options():
        L.append(r'\code{' + esc(tag) + r'} & \code{' + esc(key) +
                 r'} & ' + dflt + r'\\')
    return '\n'.join(L) + '\n'

body = table()
obody = option_table()
if '--write' in sys.argv:
    s = open(TEX).read()
    a, b = s.index(BEG), s.index(END)
    s = s[:a] + BEG + body + s[b:]
    if OBEG in s:
        oa, ob = s.index(OBEG), s.index(OEND)
        s = s[:oa] + OBEG + obody + s[ob:]
    open(TEX, 'w').write(s)
    print(f'wrote {len(rows())} keys and {len(options())} options into the note')
elif '--check' in sys.argv:
    s = open(TEX).read()
    if BEG not in s:
        print('  the note has no generated-table markers'); sys.exit(1)
    cur = s[s.index(BEG)+len(BEG):s.index(END)]
    if cur != body: sys.exit(1)
    # the option table too, if the note carries one
    if OBEG in s:
        ocur = s[s.index(OBEG)+len(OBEG):s.index(OEND)]
        if ocur != obody: sys.exit(1)
    sys.exit(0)
else:
    print(body)
