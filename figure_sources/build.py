"""Build the figures in manuscript order, using the frozen Python, TeX and data sources."""
from render import SRC, run, publish, tex, verify_frozen
from concurrent.futures import ThreadPoolExecutor
import sys, tempfile, argparse, shutil, os, json
from pathlib import Path
journal='JCAM'
spec={'1': ('01', 'fig01_paths.pdf'), '2': ('02', 'fig02_split.pdf'), '3': ('03', 'fig03_layers.pdf'), '4': ('04', 'fig04_limits.pdf'), '5': ('05', 'fig05_lattice.pdf'), '6': ('06', 'fig06_information.pdf'), 'S1': ('S1', 'figS1_support.pdf'), 'S2': ('S2', 'figS2_windows.pdf'), 'S3': ('S3', 'figS3_layers.pdf'), 'S4': ('S4', 'figS4_states.pdf'), 'S5': ('S5', 'figS5_trees.pdf'), 'S6': ('S6', 'figS6_chords.pdf'), 'S7': ('S7', 'figS7_spine.pdf'), 'S8': ('S8', 'figS8_backbone.pdf')}
preamble='\\documentclass[final,3p,times]{elsarticle}\\usepackage[T1]{fontenc}\\renewcommand{\\ttdefault}{lmtt}\\usepackage{amsmath,amsthm,mathtools}\\usepackage{newtxmath}'
def vector(n,target,trace):
    no=spec[n][0]
    src=SRC/journal
    with tempfile.TemporaryDirectory(prefix='drawing-') as path:
        wd=Path(path)
        for folder in ['data','layer']:
            if (src/folder).is_dir():shutil.copytree(src/folder,wd/folder)
        for f in [SRC/'plate.tex',src/'style.tex']:shutil.copyfile(f,wd/f.name)
        start=preamble
        cls=next((SRC/'classes').glob('*.cls'))
        shutil.copyfile(cls,wd/cls.name)
        run([sys.executable,'-B',src/('fig'+no+'.py')],wd)
        start+=r'\def\SearchPlot{1}\def\PlateFile{drawing.tex}'
        (wd/'print.tex').write_text(start+r'\input{plate}'+'\n')
        build=tex(wd,'print',2)
        publish(build,target)
        if trace:
            dst=trace/target.stem;dst.mkdir()
            for f in wd.iterdir():
                if f.is_file() and f.suffix in {'.tex','.dat','.json','.log','.txt'}:shutil.copyfile(f,dst/f.name)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path,help='An empty or new directory outside the source tree')
    p.add_argument('--fig',nargs='+',choices=spec,help='Figure numbers in the current manuscript')
    p.add_argument('--trace',action='store_true',help='Save generated TeX, data and plot coordinates')
    args=p.parse_args()
    verify_frozen()
    target=args.out.resolve()
    if target.is_relative_to(SRC) or (target.exists() and any(target.iterdir())):p.error('Choose an empty output directory outside the source tree')
    target.mkdir(parents=True,exist_ok=True)
    trace=target/'trace' if args.trace else None
    if trace:trace.mkdir()
    requested=list(dict.fromkeys(args.fig or spec))
    def one(n):
        no,file=spec[n];pdf=target/file
        vector(n,pdf,trace)
    with ThreadPoolExecutor(4) as ex:list(ex.map(one,requested))
if __name__=='__main__':main()
