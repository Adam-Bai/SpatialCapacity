"""Smoke test the new optional figure modules on the built-in synthetic fixture."""
import subprocess,sys,tempfile
from pathlib import Path
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"advanced"))
from common import Context
import networks,trajectories,anatomy,enrichment

def main():
    subprocess.run([sys.executable,str(ROOT/"advanced/demo.py")],check=True)
    with tempfile.TemporaryDirectory() as td:
        out=Path(td)
        c=Context(SimpleNamespace(input=ROOT/"source_data/demo_v2",output=out,demo=True,seed=0,formats="pdf"))
        for module in (networks,trajectories,anatomy,enrichment):module.run(c)
        c.finish()
        expected=["communication_map_","coexpression_edges_","regulon_edges_","wnn_map_","pseudotime_spatial_","pseudotime_embedding_","trajectory_","velocity_Synthetic","velocity_stream_","deconvolution_pies_","deconvolution_dominant_","deconvolution_atlas_","serial_sections_3d_","serial_section_projections_","multiscale_contours_","pathway_ridges","enrichment_tree_"]
        for prefix in expected:
            assert any(p.startswith(prefix) for p in c.made),prefix
        for panel in c.made:
            assert (out/(panel+".pdf")).stat().st_size>0,panel
        print("Extended figure smoke test passed:",len(c.made),"PDFs")
if __name__=="__main__":main()
