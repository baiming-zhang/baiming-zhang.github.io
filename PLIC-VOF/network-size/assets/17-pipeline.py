"""Join guarded stages;never relaunch finished configurations."""
from pathlib import Path
import os,sys,fcntl,subprocess,time,traceback
from study import R,register,write,read,now

def main():
    register();lock=(R/'pipeline.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing size pipeline retained');return
    write(R/'pipeline_process.json',dict(pid=os.getpid(),started=now()))
    stages=[('training','study.py','training_complete.json',['--mode','train']),('evaluation','evaluate.py','evaluation_complete.json',[]),('timing','timing.py','timing_complete.json',[]),('report','report.py','report_complete.json',[])]
    for name,file,marker,args in stages:
        while not (R/marker).exists():
            if not (R/file).exists():write(R/'pipeline_status.json',dict(state='awaiting_root_script',stage=name,file=file,updated=now()));time.sleep(5);continue
            write(R/'pipeline_status.json',dict(state='running',stage=name,updated=now()))
            with (R/(name+'.log')).open('ab') as log:
                result=subprocess.run([sys.executable,'-u',str(R/file),*args],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
            if result.returncode:raise RuntimeError(name+' failed;retain outputs and inspect '+name+'.log')
            if not (R/marker).exists():time.sleep(5)
    write(R/'pipeline_status.json',dict(state='ready_for_root_verification',updated=now(),next='Review results/figures,offline HTML and publication;delete watchdog only after delivery'))

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'pipeline_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
