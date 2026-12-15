"""Puts the refitted rule values into src/nmr.rs: apply.py <adjustable nmr.rs> <values> <out>"""
import re,sys
src,vals,out=sys.argv[1:4]
V={}
for l in open(vals):
    f=l.rstrip('\n').split('\t'); V[int(f[0])]=(float(f[-2]),float(f[-1]))
s=open(src).read()
s=s[:s.index('\n// ---- adjustable rule values (experiment)')]
def num(x,d):
    t=f'{x:.{d}f}'.rstrip('0'); t=t+'0' if t.endswith('.') else t
    return '0.0' if t in('-0.0','0.0') else t
carbon=[m.start() for m in re.finditer(r'    fn (?:c_shift|sp3_c|aromatic_c)\(',s)][0]
def back(m):
    i=int(m.group(1)); return num(V[i][0],1 if m.start()>carbon else 2) if i in V else m.group(2)
s=re.sub(r'\bpar\((\d+), (-?[\d.]+)\)',back,s)
F=['.ch3','.z','.beta_h']
def inc(m):
    k,f=m.group(1),m.group(2)
    if f in '012': return f'incr({k}){F[int(f)]}'
    a,b=f.split(' + ',1); return f"incr({k}){dict(zip(('3','6','13','15'),('.ar_h','.ar_c','.al_c','.c')))[a]}[{b}]"
s=re.sub(r'\[inc_par\((.*?), 10\), inc_par\(.*?, 11\), inc_par\(.*?, 12\)\]',r'incr(\1).al_h',s)
A=r'((?:[^()]|\((?:[^()]|\([^()]*\))*\))*?)'
s=re.sub(r'inc_par\('+A+r', (\d+ \+ [^()]+?|\d+)\)',inc,s)
assert 'par(' not in re.sub(r'\w+_par|compar','',s) or not re.search(r'\bpar\(|inc_par\(',s), re.findall(r'.{40}(?:\bpar|inc_par)\(.{40}',s)[:5]
names='Alkyl Cf3 Vinyl Alkynyl Aryl Cho Cor Cooh Coor Conr Cocl Cn Imine Oh Or Oar Ocor Nr Nar Nhcor No2 F Cl Br I Sr So2r P3 P5 Pplus Si B Se Te Sn Other'.split()
i=s.index('fn incr(s: Sub) -> Inc {'); j=s.index('\n}\n',i)
body=['fn incr(s: Sub) -> Inc {','    use Sub::*;','    match s {']
few=0
for k,n in enumerate(names):
    v=lambda f:V[100000+k*100+f][0] if 100000+k*100+f in V else 0.0
    h=lambda f:num(v(f),2); c=lambda f:num(v(f),1)
    body.append(f"        {n} => inc({h(0)}, {h(1)}, {h(2)}, [{h(3)}, {h(4)}, {h(5)}], [{c(6)}, {c(7)}, {c(8)}, {c(9)}], [{h(10)}, {h(11)}, {h(12)}], [{c(13)}, {c(14)}], [{c(15)}, {c(16)}, {c(17)}]),")
s=s[:i]+'\n'.join(body)+'\n    }'+s[j:]
open(out,'w').write(s)
