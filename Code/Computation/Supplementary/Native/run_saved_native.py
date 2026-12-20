                                                                         

                                                                         
                                                                          
                                                                  
   
from pathlib import Path
import argparse,hashlib,json,shutil,subprocess,sys
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--abaqus',type=Path);p.add_argument('--execute',action='store_true');a=p.parse_args()
 assert a.input.is_file() and a.input.suffix.lower()=='.inp' and not a.output.exists()
 a.output.mkdir(parents=True);files=[]
 for suffix in ['.inp','.model.json','.manifest.json']:
  src=a.input.with_suffix(suffix);assert src.is_file(),src;dst=a.output/src.name;shutil.copyfile(src,dst);assert sha(src)==sha(dst)
  files.append(dict(Path=dst.name,SourceSHA256=sha(src),SHA256=sha(dst)))
 inp=a.output/a.input.name;assert len(str(inp.resolve()))<220,'Use a shorter output directory'
 report=dict(Prepared=True,Executed=False,ScientificComparisonPassed=False,Files=files,CPUs=2,MemoryMB=2048)
 if a.execute:
  assert a.abaqus and a.abaqus.is_file()
  from owned_windows_job import run_owned
  policy=dict(StartFreeGiB=7.25,HostReserveGiB=2.,MaximumGroupPrivateGiB=5.,MaximumGroupWorkingGiB=5.,SampleInterval_s=.5)
  def call(args,label,timeout):
   argv=[str(a.abaqus.resolve())]+args
   if a.abaqus.suffix.lower() in {'.bat','.cmd'}:argv=['cmd.exe','/d','/s','/c',subprocess.list2cmdline(argv)]
   g=a.output/label;g.mkdir();z=run_owned(argv,a.output,g/'console.log',g/'process_report.json',policy,timeout)
   assert z.get('Pass') is True,(label,z);return z
  solver=call(['job='+inp.stem,'input='+inp.name,'cpus=2','memory=2048 mb','interactive'],'Solver',1800)
  assert inp.with_suffix('.sta').is_file() and 'COMPLETED SUCCESSFULLY' in inp.with_suffix('.sta').read_text(errors='replace').upper()
  call(['python',str(HERE/'extract_native.py'),str(inp.resolve())],'StaticExtraction',300)
  call(['python',str(HERE/'extract_spectrum.py'),str(inp.resolve())],'SpectrumExtraction',300)
  report.update(Executed=True,SolverAndExtractionPassed=True,ScientificComparisonPassed=False,Scope='Reexecution and raw extraction only; apply the published comparison tolerances separately')
 (a.output/'run_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(report))
if __name__=='__main__':main()
