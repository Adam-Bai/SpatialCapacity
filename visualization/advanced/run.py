import argparse
from pathlib import Path
from common import Context
import spatial,mechanism,benchmark,biology,profiles,networks,trajectories,anatomy,enrichment

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--formats",default="pdf")
    p.add_argument("--demo",action="store_true")
    p.add_argument("--seed",type=int,default=0)
    a=p.parse_args();c=Context(a)
    for module in (benchmark,spatial,mechanism,biology,profiles,networks,trajectories,anatomy,enrichment): module.run(c)
    c.finish()
if __name__=="__main__":main()
