"""Create an offline index of the current manifest-listed panels."""
import argparse,html,json
from pathlib import Path
from urllib.parse import quote

def gallery(root):
    root=Path(root);sections=[];counts={};esc=html.escape
    paths={"python":"python_manifest.json","R":"r_manifest.json","advanced_python":"advanced_manifest.json","advanced_R":"r_advanced_manifest.json","qc":"advanced_manifest.json"}
    demos=set()
    for name,manifest in paths.items():
        p=root/name/manifest
        if not p.exists():continue
        info=json.loads(p.read_text());demos.add(bool(info.get("demo",False)))
        panels=info.get("produced",[]);panels=[panels] if isinstance(panels,str) else panels or []
        cards=[]
        for stem in panels:
            if Path(stem).name!=stem:raise ValueError("Invalid manifest panel name")
            links=[];preview=""
            for ext in ["pdf","svg","png","tiff"]:
                rel=Path(name)/(stem+"."+ext)
                if not (root/rel).is_file():continue
                url=quote(rel.as_posix(),safe="/")
                links.append(f'<a href="{url}">{ext.upper()}</a>')
                if ext in {"png","svg"} and not preview:preview=f'<img loading="lazy" src="{url}" alt="{esc(stem)}">'
            cards.append(f'<article>{preview}<h3>{esc(stem)}</h3><div>{" · ".join(links) or "Missing output"}</div></article>')
        counts[name]=len(cards)
        sections.append(f'<h2>{esc(name)} ({len(cards)})</h2><div class="grid">{"".join(cards)}</div>')
    if len(demos)>1:raise ValueError("Mixed real and synthetic manifests")
    demo=bool(demos and True in demos);title="SYNTHETIC DEMO — NOT RESULTS" if demo else "SpatialTranscriptomicsViz figure gallery"
    page=f'''<!doctype html><html lang="en"><meta charset="utf-8"><title>{title}</title>
<style>body{{font:15px system-ui,sans-serif;margin:32px;color:#30343b;background:#fafafa}}.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(230px,1fr));gap:12px}}article{{background:white;border:1px solid #ddd;padding:12px;overflow-wrap:anywhere}}img{{width:100%;height:160px;object-fit:contain}}h3{{font-size:13px}}a{{color:#2878b5}}</style>
<h1>{title}</h1><p>{sum(counts.values())} manifest-listed panels. PDF links retain original quality. Rebuild with PNG or SVG for thumbnails.</p>{"".join(sections)}</html>'''
    (root/"index.html").write_text(page,encoding="utf-8");print("Gallery:",root/"index.html",counts)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("output",type=Path);gallery(p.parse_args().output)
