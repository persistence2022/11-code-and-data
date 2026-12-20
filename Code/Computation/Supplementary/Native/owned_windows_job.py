                                                                       

                                                                             
                                                                        
                                                                        
   
from __future__ import annotations
import ctypes as C
from ctypes import wintypes as W
from datetime import datetime, timezone
import hashlib
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import time

GIB=1024**3
K=C.WinDLL('kernel32',use_last_error=True)
P=C.WinDLL('psapi',use_last_error=True)
SIZE=C.c_size_t
ULONG_PTR=SIZE

class STARTUPINFO(C.Structure):
    _fields_=[('cb',W.DWORD),('lpReserved',W.LPWSTR),('lpDesktop',W.LPWSTR),('lpTitle',W.LPWSTR),
      ('dwX',W.DWORD),('dwY',W.DWORD),('dwXSize',W.DWORD),('dwYSize',W.DWORD),
      ('dwXCountChars',W.DWORD),('dwYCountChars',W.DWORD),('dwFillAttribute',W.DWORD),
      ('dwFlags',W.DWORD),('wShowWindow',W.WORD),('cbReserved2',W.WORD),
      ('lpReserved2',C.POINTER(W.BYTE)),('hStdInput',W.HANDLE),('hStdOutput',W.HANDLE),('hStdError',W.HANDLE)]
class PROCESS_INFORMATION(C.Structure):
    _fields_=[('hProcess',W.HANDLE),('hThread',W.HANDLE),('dwProcessId',W.DWORD),('dwThreadId',W.DWORD)]
class IO_COUNTERS(C.Structure):
    _fields_=[(x,C.c_ulonglong) for x in ('ReadOperationCount','WriteOperationCount','OtherOperationCount','ReadTransferCount','WriteTransferCount','OtherTransferCount')]
class BASIC_LIMIT(C.Structure):
    _fields_=[('PerProcessUserTimeLimit',C.c_longlong),('PerJobUserTimeLimit',C.c_longlong),
      ('LimitFlags',W.DWORD),('MinimumWorkingSetSize',SIZE),('MaximumWorkingSetSize',SIZE),
      ('ActiveProcessLimit',W.DWORD),('Affinity',ULONG_PTR),('PriorityClass',W.DWORD),('SchedulingClass',W.DWORD)]
class EXTENDED_LIMIT(C.Structure):
    _fields_=[('BasicLimitInformation',BASIC_LIMIT),('IoInfo',IO_COUNTERS),('ProcessMemoryLimit',SIZE),
      ('JobMemoryLimit',SIZE),('PeakProcessMemoryUsed',SIZE),('PeakJobMemoryUsed',SIZE)]
class MEMORY_STATUS(C.Structure):
    _fields_=[('dwLength',W.DWORD),('dwMemoryLoad',W.DWORD)]+[(x,C.c_ulonglong) for x in
      ('ullTotalPhys','ullAvailPhys','ullTotalPageFile','ullAvailPageFile','ullTotalVirtual','ullAvailVirtual','ullAvailExtendedVirtual')]
class MEMORY_COUNTERS(C.Structure):
    _fields_=[('cb',W.DWORD),('PageFaultCount',W.DWORD)]+[(x,SIZE) for x in
      ('PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage',
       'QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage','PrivateUsage')]

def api(dll,name,result,args):
    f=getattr(dll,name);f.restype=result;f.argtypes=args;return f
CreateJob=api(K,'CreateJobObjectW',W.HANDLE,[C.c_void_p,W.LPCWSTR])
SetJob=api(K,'SetInformationJobObject',W.BOOL,[W.HANDLE,C.c_int,C.c_void_p,W.DWORD])
QueryJob=api(K,'QueryInformationJobObject',W.BOOL,[W.HANDLE,C.c_int,C.c_void_p,W.DWORD,C.POINTER(W.DWORD)])
Assign=api(K,'AssignProcessToJobObject',W.BOOL,[W.HANDLE,W.HANDLE])
TerminateJob=api(K,'TerminateJobObject',W.BOOL,[W.HANDLE,W.UINT])
CreateProcess=api(K,'CreateProcessW',W.BOOL,[W.LPCWSTR,W.LPWSTR,C.c_void_p,C.c_void_p,W.BOOL,W.DWORD,C.c_void_p,W.LPCWSTR,C.POINTER(STARTUPINFO),C.POINTER(PROCESS_INFORMATION)])
Resume=api(K,'ResumeThread',W.DWORD,[W.HANDLE])
Wait=api(K,'WaitForSingleObject',W.DWORD,[W.HANDLE,W.DWORD])
GetExit=api(K,'GetExitCodeProcess',W.BOOL,[W.HANDLE,C.POINTER(W.DWORD)])
Close=api(K,'CloseHandle',W.BOOL,[W.HANDLE])
OpenProcess=api(K,'OpenProcess',W.HANDLE,[W.DWORD,W.BOOL,W.DWORD])
InJob=api(K,'IsProcessInJob',W.BOOL,[W.HANDLE,W.HANDLE,C.POINTER(W.BOOL)])
ProcessTimes=api(K,'GetProcessTimes',W.BOOL,[W.HANDLE,C.POINTER(W.FILETIME),C.POINTER(W.FILETIME),C.POINTER(W.FILETIME),C.POINTER(W.FILETIME)])
MemoryStatus=api(K,'GlobalMemoryStatusEx',W.BOOL,[C.POINTER(MEMORY_STATUS)])
ProcessMemory=api(P,'GetProcessMemoryInfo',W.BOOL,[W.HANDLE,C.POINTER(MEMORY_COUNTERS),W.DWORD])
TerminateProcess=api(K,'TerminateProcess',W.BOOL,[W.HANDLE,W.UINT])

def checked(ok):
    if not ok: raise C.WinError(C.get_last_error())
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def utc():return datetime.now(timezone.utc).isoformat()
def put(path,data):
    with Path(path).open('x',encoding='utf-8') as f:json.dump(data,f,ensure_ascii=False,indent=2)
def free_gib():
    m=MEMORY_STATUS();m.dwLength=C.sizeof(m);checked(MemoryStatus(C.byref(m)));return m.ullAvailPhys/GIB
def creation_ticks(handle):
    ft=[W.FILETIME() for _ in range(4)];checked(ProcessTimes(handle,*[C.byref(x) for x in ft]));return (ft[0].dwHighDateTime<<32)|ft[0].dwLowDateTime
def job_pids(job):
    capacity=64
    while capacity<=65536:
        class PID_LIST(C.Structure):
            _fields_=[('Assigned',W.DWORD),('Listed',W.DWORD),('PIDs',ULONG_PTR*capacity)]
        value=PID_LIST();needed=W.DWORD()
        if QueryJob(job,3,C.byref(value),C.sizeof(value),C.byref(needed)):
            return [int(value.PIDs[i]) for i in range(value.Listed)]
        error=C.get_last_error()
        if error!=234:raise C.WinError(error)
        capacity*=2
    raise RuntimeError('Unexpectedly large owned process group')
def sample(job):
    rows=[]
    for pid in job_pids(job):
        handle=OpenProcess(0x0400|0x0010|0x00100000,False,pid)
        if not handle:
            if C.get_last_error()==87:continue                                     
            raise C.WinError(C.get_last_error())
        try:
            belongs=W.BOOL();checked(InJob(handle,job,C.byref(belongs)))
            if not belongs.value:continue                                              
            mem=MEMORY_COUNTERS();mem.cb=C.sizeof(mem)
            if not ProcessMemory(handle,C.byref(mem),C.sizeof(mem)):
                error=C.get_last_error()
                if Wait(handle,0)==0:continue
                raise C.WinError(error)
            rows.append(dict(PID=pid,CreationFILETIME=creation_ticks(handle),WorkingGiB=mem.WorkingSetSize/GIB,PrivateGiB=mem.PrivateUsage/GIB))
        finally:Close(handle)
    return dict(UTC=utc(),HostFreeGiB=free_gib(),Processes=rows,
      GroupWorkingGiB=sum(x['WorkingGiB'] for x in rows),GroupPrivateGiB=sum(x['PrivateGiB'] for x in rows))

def command_line(argv):
    argv=[str(x) for x in argv]
    executable=Path(argv[0]).resolve()
    if not executable.is_file():raise FileNotFoundError(executable)
    argv[0]=str(executable)
    if executable.suffix.lower() in ('.bat','.cmd'):
                                                                             
                                                                            
        if any(any(c in a for c in '\r\n"%!?&|<>^') for a in argv):
            raise ValueError('Batch arguments contain prohibited shell metacharacters')
        cmd=Path(os.environ['SystemRoot'])/'System32/cmd.exe'
        return str(cmd),subprocess.list2cmdline([str(cmd)])+' /d /s /c "'+' '.join('"'+a+'"' for a in argv)+'"'
    return str(executable),subprocess.list2cmdline(argv)

def run_owned(argv,folder,log_path,report_path,policy,timeout_s):
                                                                           
    folder=Path(folder).resolve();log_path=Path(log_path).resolve();report_path=Path(report_path).resolve()
    if report_path.exists() or log_path.exists():raise FileExistsError('Execution evidence must be new')
    if not folder.is_dir():raise FileNotFoundError(folder)
    for key in ('StartFreeGiB','HostReserveGiB','MaximumGroupPrivateGiB','MaximumGroupWorkingGiB','SampleInterval_s'):
        if not isinstance(policy[key],(int,float)) or policy[key]<=0:raise ValueError(key)
    if policy['SampleInterval_s']>1 or timeout_s<=0:raise ValueError('Invalid guard timing')
    app,command=command_line(argv);started=time.perf_counter()
    report=dict(SchemaVersion='owned-native-command',StartedUTC=utc(),Arguments=list(map(str,argv)),
      Application=app,CommandLine=command,Folder=str(folder),Policy=policy,Timeout_s=timeout_s,
      SourceSHA256=sha(__file__),State='STARTING',Pass=False,Launched=False,OwnershipVerified=False,
      ForcedOwnedCleanup=False,InterruptionReason=None,Error=None,CleanupErrors=[],Samples=[],
      Classification='Operational status only; no physical feasibility or discretization conclusion')
    initial=free_gib();report['InitialFreeGiB']=initial
    if initial<policy['StartFreeGiB']:
        report.update(State='RESOURCE_BLOCKED_BEFORE_LAUNCH',InterruptionReason='START_FREE_MEMORY',Elapsed_s=time.perf_counter()-started,CompletedUTC=utc())
        put(report_path,report);return report
    job=None;pi=PROCESS_INFORMATION();assigned=False;log=None;null=None
    try:
        job=CreateJob(None,None);checked(job)
        limit=EXTENDED_LIMIT();limit.BasicLimitInformation.LimitFlags=0x2000                                  
        checked(SetJob(job,9,C.byref(limit),C.sizeof(limit)))
        log=log_path.open('xb');null=open(os.devnull,'rb')
        stdout_handle=msvcrt.get_osfhandle(log.fileno());stdin_handle=msvcrt.get_osfhandle(null.fileno())
        os.set_handle_inheritable(stdout_handle,True);os.set_handle_inheritable(stdin_handle,True)
        si=STARTUPINFO();si.cb=C.sizeof(si);si.dwFlags=0x100|0x1;si.wShowWindow=0
        si.hStdInput=stdin_handle;si.hStdOutput=stdout_handle;si.hStdError=stdout_handle
        checked(CreateProcess(app,C.create_unicode_buffer(command),None,None,True,0x4|0x08000000,None,str(folder),C.byref(si),C.byref(pi)))
        report.update(Launched=True,RootPID=pi.dwProcessId,RootCreationFILETIME=creation_ticks(pi.hProcess))
        checked(Assign(job,pi.hProcess));assigned=True
        belongs=W.BOOL();checked(InJob(pi.hProcess,job,C.byref(belongs)));checked(belongs.value)
        report.update(OwnershipVerified=True,Ownership='Created suspended; assigned to private kernel job before ResumeThread',RootAssignedBeforeResume=True)
        if Resume(pi.hThread)==0xffffffff:raise C.WinError(C.get_last_error())
        Close(pi.hThread);pi.hThread=None
        while True:
            row=sample(job);row['Elapsed_s']=time.perf_counter()-started
            report['Samples'].append(row)
            with report_path.with_suffix('.samples.jsonl').open('a',encoding='utf-8') as stream:stream.write(json.dumps(row)+'\n')
            if not job_pids(job):break
            reason=None
            if row['Elapsed_s']>timeout_s:reason='TIMEOUT'
            elif row['HostFreeGiB']<policy['HostReserveGiB']:reason='HOST_RESERVE'
            elif row['GroupPrivateGiB']>policy['MaximumGroupPrivateGiB']:reason='GROUP_PRIVATE_MEMORY'
            elif row['GroupWorkingGiB']>policy['MaximumGroupWorkingGiB']:reason='GROUP_WORKING_MEMORY'
            if reason:
                report['InterruptionReason']=reason;checked(TerminateJob(job,23));report['ForcedOwnedCleanup']=True;break
            time.sleep(policy['SampleInterval_s'])
        code=W.DWORD();checked(GetExit(pi.hProcess,C.byref(code)));report['ReturnCode']=int(code.value)
        report['State']='RESOURCE_INTERRUPTION' if report['InterruptionReason'] else ('COMPLETED' if code.value==0 else 'COMMAND_FAILED')
    except BaseException as error:
        report.update(Error=dict(Type=type(error).__name__,Message=str(error)),State='GUARD_OR_LAUNCH_ERROR')
    finally:
        try:
            if assigned:
                remaining=job_pids(job)
                if remaining:checked(TerminateJob(job,23));report['ForcedOwnedCleanup']=True
                deadline=time.monotonic()+10
                while job_pids(job) and time.monotonic()<deadline:time.sleep(.05)
                report['OwnedPIDsRemaining']=job_pids(job)
                if report['OwnedPIDsRemaining']:report['CleanupErrors'].append('Owned job remained after termination wait')
            elif pi.hProcess:
                                                                             
                checked(TerminateProcess(pi.hProcess,23));Wait(pi.hProcess,10000)
                report['ForcedOwnedCleanup']=True;report['OwnedPIDsRemaining']=[]
        except BaseException as error:report['CleanupErrors'].append(str(error))
        for handle in (pi.hThread,pi.hProcess,job):
            if handle:Close(handle)
        for stream in (log,null):
            if stream:stream.close()
        report.update(CompletedUTC=utc(),Elapsed_s=time.perf_counter()-started)
        report['Pass']=report['State']=='COMPLETED' and not report['CleanupErrors'] and not report.get('OwnedPIDsRemaining')
        report['ObservedPeakGroupWorkingGiB']=max((x['GroupWorkingGiB'] for x in report['Samples']),default=0)
        report['ObservedPeakGroupPrivateGiB']=max((x['GroupPrivateGiB'] for x in report['Samples']),default=0)
        report['PeakMeaning']='Sampled sum of kernel-job member processes, not an Abaqus capacity guarantee'
        if log_path.exists():report['Log']=dict(Path=str(log_path),SHA256=sha(log_path))
        put(report_path,report)
    return report
