"""Export one native FFT validation at higher pupil sampling in an isolated session."""
import argparse
from pathlib import Path
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('config',type=int)
    p.add_argument('file',type=Path)
    p.add_argument('--samples',type=int,choices=[512,1024,2048],default=1024)
    a=p.parse_args()
    dest=a.file.resolve()
    with connect(a.design) as (s,api):
        s.MCE.SetCurrentConfiguration(a.config)
        tool=s.Analyses.New_Analysis(api.Analysis.AnalysisIDM.FftMtf)
        try:
            settings=tool.GetSettings().__implementation__
            settings.MaximumFrequency=50.
            settings.SampleSize=getattr(api.Analysis.SampleSizes,f'S_{a.samples}x{a.samples}')
            tool.ApplyAndWaitForCompletion()
            if not tool.GetResults().GetTextFile(str(dest)) or not dest.is_file():
                raise RuntimeError(f'Native FFT text export failed: {dest}')
        finally:
            tool.Close()

if __name__=='__main__':
    main()

