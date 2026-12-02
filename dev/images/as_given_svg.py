"""The illustration of `constrain_rotation ... as_given` (docs/src/constraints/images/as_given.svg):
    python3 dev/images/as_given_svg.py
"""
import math, os
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
# the heavy atoms of POPC (src/Recipes/lipids/popc.pdb: centered, head along +z)
atoms=[]
for l in open(os.path.join(root, 'src', 'Recipes', 'lipids', 'popc.pdb')):
    if l.startswith('ATOM') and l[76:78].strip() != 'H':
        atoms.append((l[76:78].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])))
colors = {'C': ('#4a4a4a', '#222'), 'O': ('#e03131', '#a51111'), 'N': ('#1c7ed6', '#0b4f8a'), 'P': ('#f08c00', '#a65f00')}
def Rx(t):
    c,s=math.cos(t),math.sin(t); return [[1,0,0],[0,c,-s],[0,s,c]]
def Ry(t):
    c,s=math.cos(t),math.sin(t); return [[c,0,s],[0,1,0],[-s,0,c]]
def Rz(t):
    c,s=math.cos(t),math.sin(t); return [[c,-s,0],[s,c,0],[0,0,1]]
def mul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def app(A,v): return [sum(A[i][k]*v[k] for k in range(3)) for i in range(3)]
V = mul(Rx(math.radians(-75)), Rz(math.radians(30)))
S = 8.0
def proj(p, ox, oy):
    q = app(V, p); return (ox + S*q[0], oy - S*q[1], q[2])
def f(x): return f"{x:.1f}"
out=[]
W,H=720,420
out.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{round(1.3*W)}" height="{round(1.3*H)}" font-family="Helvetica, Arial, sans-serif">')
out.append('<defs><marker id="ah" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="11" markerHeight="11" markerUnits="userSpaceOnUse" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker>'
           '<marker id="ahg" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="11" markerHeight="11" markerUnits="userSpaceOnUse" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#777"/></marker>'
           '<marker id="aho" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="11" markerHeight="11" markerUnits="userSpaceOnUse" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#d9480f"/></marker>'
           '<marker id="ahb" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="11" markerHeight="11" markerUnits="userSpaceOnUse" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#1c7ed6"/></marker></defs>')
out.append(f'<rect x="0" y="0" width="{W}" height="{H}" rx="10" fill="#ffffff" stroke="#dddddd"/>')
def line(a,b,color,width,marker=None,dash=None):
    m = f' marker-end="url(#{marker})"' if marker else ''
    d = f' stroke-dasharray="{dash}"' if dash else ''
    out.append(f'<line x1="{f(a[0])}" y1="{f(a[1])}" x2="{f(b[0])}" y2="{f(b[1])}" stroke="{color}" stroke-width="{width}" stroke-linecap="round"{m}{d}/>')
def text(x,y,s,color="#333",size=14,anchor="middle",weight="normal",style="normal"):
    out.append(f'<text x="{f(x)}" y="{f(y)}" fill="{color}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}" font-style="{style}">{s}</text>')
def molecule(R, ox, oy):
    pts=[(el, app(R,(x,y,z))) for el,x,y,z in atoms]
    items=[]
    for i in range(len(pts)):
        for j in range(i+1,len(pts)):
            d=math.dist(pts[i][1],pts[j][1])
            if d < 1.9:
                a=proj(pts[i][1],ox,oy); b=proj(pts[j][1],ox,oy)
                items.append(((a[2]+b[2])/2-0.01, 'b', a, b))
    for el,p in pts:
        items.append((proj(p,ox,oy)[2], el, proj(p,ox,oy)))
    for it in sorted(items, key=lambda t: t[0]):
        if it[1]=='b': line(it[2],it[3],"#555",2.5)
        else:
            fill, stroke = colors[it[1]]
            r = 3.5 if it[1]=='C' else 4.5
            out.append(f'<circle cx="{f(it[2][0])}" cy="{f(it[2][1])}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
def labaxes(ox, oy, L=11):
    o=proj((0,0,0),ox,oy)
    for v,name in (((L,0,0),'x'),((0,L,0),'y'),((0,0,21),'z')):
        e=proj(v,ox,oy); line(o,e,"#777",1.6,"ahg","5 4")
        dx,dy=e[0]-o[0],e[1]-o[1]; n=math.hypot(dx,dy)
        text(e[0]+12*dx/n, e[1]+12*dy/n+5, name, "#777", 15, style="italic")
# Panel 1: the structure file
ox1, oy1 = 185, 245
labaxes(ox1, oy1)
o=proj((0,0,0),ox1,oy1); e=proj((0,0,19),ox1,oy1)
line(o,e,"#d9480f",3,"aho")
molecule(Rz(0), ox1, oy1)
text(e[0]+10, e[1]+4, "z of the file", "#d9480f", 14, anchor="start")
text(ox1, 30, "In the structure file", "#222", 16, weight="bold")
# Panel 2: packed, constrain_rotation z 0. 15. as_given
ox2, oy2 = 520, 245
half = math.radians(15)
Hc = 19.0
# cone around lab z
rim=[proj((Hc*math.tan(half)*math.cos(t), Hc*math.tan(half)*math.sin(t), Hc), ox2, oy2) for t in [2*math.pi*k/72 for k in range(73)]]
o=proj((0,0,0),ox2,oy2)
# silhouette: apex to the leftmost and rightmost rim points
left=min(rim,key=lambda p:p[0]); right=max(rim,key=lambda p:p[0])
out.append(f'<path d="M{f(o[0])},{f(o[1])} L{f(left[0])},{f(left[1])} ' + ' '.join(f'L{f(p[0])},{f(p[1])}' for p in rim) + f' L{f(right[0])},{f(right[1])} Z" fill="#d9480f" fill-opacity="0.10" stroke="none"/>')
out.append('<polyline points="' + ' '.join(f'{f(p[0])},{f(p[1])}' for p in rim) + '" fill="none" stroke="#d9480f" stroke-opacity="0.6" stroke-width="1.3"/>')
line(o,left,"#d9480f",1.3); line(o,right,"#d9480f",1.3)
labaxes(ox2, oy2)
# the molecule: turned by 50° about z, and tilted by 11° about a horizontal axis
R = mul(Rx(math.radians(11)), mul(Ry(math.radians(4)), Rz(math.radians(50))))
e=proj(app(R,(0,0,19)),ox2,oy2)
line(o,e,"#d9480f",3,"aho")
molecule(R, ox2, oy2)
# rotation about z: an arc around the lab z axis, above the molecule
zc, rc = 16.0, 3.0
arc=[proj(app(R,(rc*math.cos(t), rc*math.sin(t), zc)), ox2, oy2) for t in [math.radians(a) for a in range(-60, 241, 5)]]
out.append('<polyline points="' + ' '.join(f'{f(p[0])},{f(p[1])}' for p in arc) + '" fill="none" stroke="#1c7ed6" stroke-width="2.2" marker-end="url(#ahb)"/>')
top=proj(app(R,(0,0,zc)),ox2,oy2)

cone_lab=proj((Hc*math.tan(half), 0, Hc), ox2, oy2)
text(right[0]+8, right[1]+22, "z of the file within", "#d9480f", 14, anchor="start")
text(right[0]+8, right[1]+40, "0° ± 15° of z", "#d9480f", 14, anchor="start")
text(right[0]+8, right[1]+72, "free rotation", "#1c7ed6", 14, anchor="start")
text(right[0]+8, right[1]+90, "about this axis", "#1c7ed6", 14, anchor="start")
text(ox2-5, 30, "Packed: constrain_rotation z 0. 15. as_given", "#222", 16, weight="bold")
out.append('</svg>')
open(os.path.join(root, 'docs', 'src', 'constraints', 'images', 'as_given.svg'), 'w').write('\n'.join(out))
