import re
p='src/nmr.rs'; s=open(p).read()
# 1. fields of the increment table
F=[('ch3',0),('z',1),('beta_h',2)]
n={}
def sub(pat,rep):
    global s
    s,c=re.subn(pat,rep,s); n[pat]=c
A=r'incr\(((?:[^()]|\((?:[^()]|\([^()]*\))*\))*)\)'
sub(A+r'\.ch3\b',r'inc_par(\1, 0)'); sub(A+r'\.z\b',r'inc_par(\1, 1)'); sub(A+r'\.beta_h\b',r'inc_par(\1, 2)')
sub(A+r'\.ar_h\[([^\]]+)\]',r'inc_par(\1, 3 + \2)'); sub(A+r'\.ar_c\[([^\]]+)\]',r'inc_par(\1, 6 + \2)')
sub(A+r'\.al_h\b',r'[inc_par(\1, 10), inc_par(\1, 11), inc_par(\1, 12)]'); sub(A+r'\.al_c\[([^\]]+)\]',r'inc_par(\1, 13 + \2)'); sub(A+r'\.c\[([^\]]+)\]',r'inc_par(\1, 15 + \2)')
print(n, 'left', re.findall(r'incr\(.*',s))
# 2. the other numbers of the rules
names=[]
def wrap(fn):
    global s
    i=s.index('    fn '+fn+'('); j=s.index('\n    }\n',i)
    body=s[i:j]; out=[]
    head,rest=body.split('\n',1); out.append(head)
    for l in rest.split('\n'):
        code,_,com=l.partition('//')
        if not re.search(r'clamp|normalized|rot\(|length\(|jn|as_bytes',code):
            def w(m):
                names.append(fn+': '+code.strip()[:90]+' ['+m.group(0)+']'); return f'par({len(names)-1}, {m.group(0)})'
            # not thresholds such as "z > 3.0"
            code=re.sub(r'(?<![\w.])(?:(?<=[\[(,] )|(?<=[\[(,])|(?<== )|(?<=\{ )|(?<=> )|(?<=\+ )|(?<=\* )|^|(?<=\s))-?\d+\.\d+(?![\w.])',lambda m: m.group(0) if re.search(r'[a-z] > $|[a-z] < $|f64 = $|let mut s = $X|let mut beta = $|let mut best',code[:m.start()]) else w(m),code)
        out.append(code+(_+com if _ else ''))
    s=s[:i]+'\n'.join(out)+s[j:]
for f in ('ortho_hbond','amide_h','h_sites','sp3_h','aromatic_h','alkene_h','c_shift','sp3_c','aromatic_c'): wrap(f)
s+='''
// ---- adjustable rule values (experiment)
pub type Values = std::collections::HashMap<u32, f64>;
pub static VALUES: std::sync::RwLock<Option<std::sync::Arc<Values>>> = std::sync::RwLock::new(None);
thread_local! {
    pub static MINE: std::cell::RefCell<Option<std::sync::Arc<Values>>> = const { std::cell::RefCell::new(None) };
    pub static BUMP: std::cell::Cell<(u32, f64)> = const { std::cell::Cell::new((u32::MAX, 0.0)) };
    pub static SEEN: std::cell::RefCell<Option<std::collections::BTreeMap<u32, f64>>> = const { std::cell::RefCell::new(None) };
}
pub const TABLE: u32 = 100_000;
fn par(id: u32, default: f64) -> f64 {
    let v = MINE.with_borrow_mut(|m| {
        if m.is_none() {
            *m = Some(VALUES.read().unwrap().clone().unwrap_or_default());
        }
        m.as_ref().unwrap().get(&id).copied().unwrap_or(default)
    });
    SEEN.with_borrow_mut(|s| if let Some(s) = s { s.insert(id, v); });
    let (b, d) = BUMP.get();
    if b == id { v + d } else { v }
}
fn inc_par(s: Sub, f: usize) -> f64 {
    let t = incr(s);
    let v = [t.ch3, t.z, t.beta_h, t.ar_h[0], t.ar_h[1], t.ar_h[2], t.ar_c[0], t.ar_c[1], t.ar_c[2], t.ar_c[3], t.al_h[0], t.al_h[1], t.al_h[2], t.al_c[0], t.al_c[1], t.c[0], t.c[1], t.c[2]][f];
    par(TABLE + s as u32 * 100 + f as u32, v)
}
'''
open(p,'w').write(s); open('par_names.txt','w').write('\n'.join(names)+'\n'); print(len(names))
