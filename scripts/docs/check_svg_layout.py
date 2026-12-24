#!/usr/bin/env python3
"""Measure every documentation SVG in headless Chrome and report layout faults.

    python3 scripts/docs/check_svg_layout.py [slug ...]

- text that overlaps other text, leaves the canvas or crosses a panel border
  (single characters are exempt from the last one: step badges sit on corners);
- text smaller than ``MIN_PX`` at the width of the documentation column;
- animated curves whose dash pattern is shorter than the curve (drawn cut).

``check_animated_svgs.py`` covers what can be read from the source; this one
needs real glyph widths, hence the browser. Exit code 1 if anything is reported.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SVG = Path(__file__).resolve().parents[2] / "docs/public/svg"
COLUMN = 688       # px, content width of the VitePress theme
MIN_PX = 9.0
JS = """
const out=[];
for(const w of document.querySelectorAll('.w')){
  const s=w.querySelector('svg'),vb=s.viewBox.baseVal,q=s.getBoundingClientRect(),k=vb.width/q.width;
  const box=e=>{const b=e.getBoundingClientRect();return [(b.left-q.left)*k,(b.top-q.top)*k,(b.right-q.left)*k,(b.bottom-q.top)*k]};
  const T=[...w.querySelectorAll('text')].filter(t=>t.textContent.trim()).map(t=>{const b=box(t),fs=parseFloat(t.getAttribute('font-size'));
    if(!t.getAttribute('transform')){const m=(b[1]+b[3])/2;b[1]=m-fs*.42;b[3]=m+fs*.42}return {b,fs,s:t.textContent}});
  const F=[],hit=(a,b)=>Math.min(Math.min(a[2],b[2])-Math.max(a[0],b[0]),Math.min(a[3],b[3])-Math.max(a[1],b[1]));
  T.forEach((t,i)=>{
    if(t.b[0]<-1||t.b[1]<-1||t.b[2]>vb.width+1||t.b[3]>vb.height+1)F.push('outside: '+t.s);
    const px=t.fs*COLUMN/vb.width;if(px<MIN_PX)F.push('small '+px.toFixed(1)+'px: '+t.s);
    for(let j=i+1;j<T.length;j++)if(hit(t.b,T[j].b)>1.5)F.push('overlap: '+t.s+' | '+T[j].s);
  });
  for(const r of w.querySelectorAll('rect')){const st=r.getAttribute('stroke');if(!st||st==='none'||r.closest('defs'))continue;
    const b=box(r);if(b[2]-b[0]<40||b[3]-b[1]<18)continue;
    for(const t of T){if(t.s.length>1&&hit(t.b,b)>1.5&&(t.b[0]<b[0]||t.b[2]>b[2]+.5||t.b[1]<b[1]||t.b[3]>b[3]+.5))F.push('border: '+t.s)}}
  for(const p of w.querySelectorAll('path.sf-draw'))if(!p.hasAttribute('pathLength')&&p.getTotalLength()>400)F.push('cut curve: '+Math.round(p.getTotalLength())+' px');
  out.push([w.dataset.n,[...new Set(F)]]);
}
document.body.innerHTML='';const o=document.createElement('pre');o.textContent='@@'+JSON.stringify(out)+'@@';document.body.append(o);
"""


def main() -> None:
    chrome = next((c for c in ("google-chrome", "chromium", "chromium-browser", "chrome") if shutil.which(c)), None)
    if not chrome:
        sys.exit("check_svg_layout: no Chrome or Chromium on PATH")
    names = sys.argv[1:] or sorted(p.stem for p in SVG.glob("*.svg"))
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp, "page.html")
        body = "".join(f'<div class=w data-n="{n}" style="width:{COLUMN}px">{(SVG / f"{n}.svg").read_text(encoding="utf-8")}</div>' for n in names)
        js = JS.replace("COLUMN", str(COLUMN)).replace("MIN_PX", str(MIN_PX))
        page.write_text(f"<!doctype html><meta charset=utf-8><style>*{{animation:none!important}}</style><body>{body}<script>{js}</script>", encoding="utf-8")
        dom = subprocess.run([chrome, "--headless=new", "--disable-gpu", "--force-prefers-reduced-motion", f"--user-data-dir={tmp}/profile", "--dump-dom", page.as_uri()],
                             capture_output=True, text=True, timeout=120).stdout
    found = re.search(r"@@(.*)@@", dom, re.S)
    if not found:
        sys.exit("check_svg_layout: Chrome returned no measurements")
    raw = found[1].replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
    report = [(n, f) for n, f in json.loads(raw) if f]
    for name, faults in report:
        print(name)
        for fault in faults:
            print(f"  {fault}")
    print(f"{len(names)} SVGs measured, {len(report)} with faults")
    sys.exit(1 if report else 0)


if __name__ == "__main__":
    main()
