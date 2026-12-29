"""SPDX-License-Identifier: Apache-2.0
Optional rebuild of the derived table from Fullerton & Berthier Fig. 5.
Run with the matching PDF and Poppler pdftocairo.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import xml.etree.ElementTree as ET
import subprocess
import sys
import re


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != "761f08f9a25eaa8fd8718af6e997e2c7c69570be0bb1df0fe3aab667e538be8d":
        raise ValueError("PDF edition differs. Recheck the axes before use.")
    with TemporaryDirectory() as folder:
        out = Path(folder)/"page.svg"
        subprocess.run(["pdftocairo","-f","5","-l","5","-svg",str(pdf),str(out)],check=True)
        root = ET.parse(out)
    paths = [p for p in root.iter() if p.get("stroke") and p.get("d")]
    def points(start):
        result = []
        for elem in paths[start:start+14]:
            numbers = list(map(float,re.findall(r"[\d.]+",elem.get("d"))))
            if len(numbers)!=4 or (result and result[-1]!=numbers[:2]):
                break
            if not result:
                result.append(numbers[:2])
            result.append(numbers[2:])
        return result
    yield "pg\tpf\tlog10_S\tlog10_t_m\tlog10_tau_alpha"
    for i,j in zip([14,37,63,117,155,168,209,221],[292,315,341,395,433,446,487,499]):
        rgb = paths[i].get("stroke")
        assert rgb == paths[j].get("stroke")
        ylegend = min(float(e.get("d").split()[2]) for e in root.iter()
                      if e.get('fill')==rgb and e.get('d','').startswith('M 498.17'))
        pg = round(24+2*((258.304794-ylegend)/.0696713-623.52)/237.78,2)
        a,b = points(i),points(j)
        assert len(a)==len(b) or (len(a),len(b))==(11,12)
        for (x,y),(u,v) in zip(a,b):
            pf = 16+(x-708.5)/190.5
            m = 4+(y-588)/352.7
            tau = 3+(u-518)/381
            s = (v-655)/302.8
            assert abs(s-(m-tau)) < .003
            yield f"{pg:.2f}\t{pf:.5f}\t{s:.5f}\t{m:.5f}\t{tau:.5f}"


if __name__=="__main__":
    for row in extract(Path(sys.argv[1])):
        print(row)
