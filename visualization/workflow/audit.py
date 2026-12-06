"""Preflight input inventory and reproducibility record; no model training."""
import argparse,csv,json,platform,subprocess,sys
from pathlib import Path
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
OPTIONAL={"metrics":{"seconds","memory_gb","mean_dim"},"spots":{"umi","entropy","RNA","Histology","Spatial"},"budget":{"seconds"}}
KEYS={"spots":["dataset","sample","spot_id"],"predictions":["dataset","sample","spot_id","method","seed"],"metrics":["dataset","sample","method","seed"],"embedding":["dataset","sample","spot_id"],"images":["dataset","sample"],"gene_spatial":["dataset","sample","spot_id","gene"],"class_metrics":["dataset","sample","domain","method"],"dimension_support":["dataset","sample","component","coordinate"],"spatial_axis":["dataset","sample","axis","spot_id"],"expression_distribution":["dataset","sample","domain","gene","unit"]}
KEYS.update({"communication_edges":["dataset","sample","sender_spot","receiver_spot","ligand","receptor"],"coexpression_edges":["dataset","sample","gene_a","gene_b"],"regulon_edges":["dataset","sample","regulator","target"],"wnn_edges":["dataset","sample","spot_a","spot_b","modality"],"pseudotime":["dataset","sample","spot_id","lineage"],"trajectory_nodes":["dataset","sample","space","node"],"trajectory_edges":["dataset","sample","space","node_a","node_b"],"velocity":["dataset","sample","space","spot_id"],"deconvolution":["dataset","sample","spot_id","cell_type"],"registered_sections":["dataset","sample","spot_id"],"contours":["dataset","sample","level","domain","polygon","vertex"],"enrichment_tree":["analysis","child"]})
KEYS["velocity_grid"]=["dataset","sample","space","x","y"]
def audit(inp,out,demo=False):
    inp=Path(inp).resolve();out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if inp.name in {"demo","demo_v2"} and not demo:raise ValueError("Synthetic fixture requires --demo")
    inventory=[];errors=[];missing=[]
    for template in sorted((ROOT/"source_data/templates").glob("*.csv")):
        name=template.stem;p=inp/template.name
        if not p.exists():missing.append(template.name);continue
        try:
            expected=set(next(csv.reader(template.open()))) - OPTIONAL.get(name,set())
            with p.open(encoding="utf-8-sig",newline="") as handle:
                reader=csv.reader(handle);header=next(reader)
                if len(header)!=len(set(header)):raise ValueError("Duplicate headers")
                absent=expected-set(header)
                if absent:raise ValueError("Missing columns: "+str(sorted(absent)))
                rows=0
                for line in reader:
                    if not line:continue
                    if len(line)!=len(header):raise ValueError("Ragged row "+str(reader.line_num))
                    rows+=1
            if not rows:raise ValueError("No observations")
            if name in KEYS:
                k=KEYS[name];d=pd.read_csv(p,usecols=k,dtype=str,keep_default_na=False)
                if (d=="").any().any() or d.duplicated(k).any():raise ValueError("Missing or duplicate keys: "+str(k))
            inventory.append({"file":p.name,"rows":rows,"bytes":p.stat().st_size,"columns":header})
        except Exception as e:errors.append({"file":p.name,"error":str(e)})
    if not inventory:errors.append({"file":"*","error":"No recognized populated tables"})
    try:commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True,stderr=subprocess.DEVNULL).strip()
    except (OSError,subprocess.CalledProcessError):commit=None
    result={"demo":demo,"git_commit":commit,"python":sys.version.split()[0],"platform":platform.platform(),"pandas":pd.__version__,"numpy":np.__version__,"input":str(inp),"tables":inventory,"missing_optional":missing,"errors":errors}
    (out/"input_audit.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    if errors:raise ValueError("Input audit failed; see "+str(out/"input_audit.json"))
    print("Preflight:",len(inventory),"tables;",len(missing),"optional tables absent")
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True,type=Path);p.add_argument("--output",required=True,type=Path);p.add_argument("--demo",action="store_true");a=p.parse_args();audit(a.input,a.output,a.demo)
