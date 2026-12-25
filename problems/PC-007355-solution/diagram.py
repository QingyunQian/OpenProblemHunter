# SPDX-License-Identifier: Apache-2.0
# Run next to check.py with "python3 -B diagram.py".
from pathlib import Path
from check import tiling, tilt, completion

def draw():
    d=['<svg xmlns="http://www.w3.org/2000/svg" width="936" height="1032" viewBox="0 0 936 1032" role="img" aria-labelledby="title desc">',
       '<title id="title">Two slab tilings and a common completion</title>',
       '<desc id="desc">Each row shows successive horizontal sections. The projected tilings of the same region have completed twists zero and one.</desc>',
       '<rect width="936" height="1032" fill="#fbfaf7"/>']
    def text(x,y,t,size=15,bold=400,color="#192b43",align="start"):
        d.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{bold}" fill="{color}" text-anchor="{align}">{t}</text>')
    text(32,41,"Two slab covers of the same region",25,700)
    text(32,69,"Original coordinates    x increases to the right, y upwards. Each cell is one cube.",15)
    text(32,103,"The six cap slabs are turquoise. Identical letters in adjacent layers indicate a vertical piece.",15)
    def tile(x0,y0,z,pts,name,fill,org):
        cells=[(x,y) for x,y,t in pts if t==z]
        if not cells:return
        dx=0 if org else 1
        left=x0+(min(x for x,y in cells)+dx)*38
        right=x0+(max(x for x,y in cells)+dx+1)*38
        top=y0+(1-max(y for x,y in cells))*38
        bottom=y0+(2-min(y for x,y in cells))*38
        d.append(f'<rect x="{left+1}" y="{top+1}" width="{right-left-2}" height="{bottom-top-2}" fill="{fill}" stroke="#374961" stroke-width="1.2" rx="3"/>')
        for i in range(left+38,right,38):d.append(f'<path d="M{i} {top+2}V{bottom-2}" stroke="#263f55" stroke-opacity=".32" stroke-dasharray="4 3"/>')
        for j in range(top+38,bottom,38):d.append(f'<path d="M{left+2} {j}H{right-2}" stroke="#263f55" stroke-opacity=".32" stroke-dasharray="4 3"/>')
        if name:text((left+right)//2,(top+bottom)//2+5,name,15,700,"#172b45","middle")
    for org in (True,False):
        y=150 if org else 630
        if not org:
            text(32,548,"Even projection and the common 3 × 4 × 4 box",23,700)
            text(32,576,"The u axis points right, v up. Gray dominoes complete both tilings. Only occupied cells are drawn.")
        for z in range(3 if org else 4):
            x=(218+232*z) if org else (188+189*z)
            text(x+(76 if org else 57),y-15,"z = "+str(z),16,700,"#374961","middle")
            for t in [0,1]:
                y0=y+177*t
                if z==0:
                    text(32,y0+71,"T"+str(t),21,700)
                    if not org:text(32,y0+97,"Tw = "+str(t),16,700,"#324965")
                for i,s in enumerate(tiling(t)):
                    c="#80c7be" if i<6 else ["#f4c26f","#f4c26f","#ee9e85","#91b2e5"][i-6]
                    name="" if i<8 else ("J" if i==8 else "K")
                    tile(x,y0,z,s if org else tilt(s),name,c,org)
                if not org:
                    for i,s in enumerate(completion()):
                        tile(x,y0,z,s,"abcd"[i] if i<4 else "","#dce1e7",org)
    text(32,1000,"In the completed boxes the ordered layer contributions to four times the twist sum to 0 and 4.",15)
    d.append("</svg>")
    return "\n".join(d)
if __name__=="__main__":
    Path("diagram.svg").write_text(draw()+"\n")
