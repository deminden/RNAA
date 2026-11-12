#!/usr/bin/env python3
"""Qualify guarded xsra parent death and inherited native-only ownership.

Runs the standalone adapter twice in fresh private output roots. The deliberate
second case kills both supervisors and manually terminates the stopped native
process after proving its kernel owner lock remains held. No archive is modified.
"""
import argparse,errno,fcntl,hashlib,json,os,pathlib,signal,sqlite3,subprocess,time
p=argparse.ArgumentParser();p.add_argument('example');p.add_argument('tool');p.add_argument('archive');p.add_argument('prefix');a=p.parse_args()
def processes():
 rows={}
 for line in subprocess.check_output(['ps','-eo','pid=,ppid=,stat=,args='],text=True).splitlines():
  parts=line.split(None,3)
  if len(parts)==4:
   pid,ppid,state,args=parts;rows[int(pid)]=(int(ppid),state,args)
 return rows
def active(pid):
 row=processes().get(pid);return row is not None and not row[1].startswith('Z')
def wait(check,seconds=8):
 end=time.monotonic()+seconds
 while not check():
  if time.monotonic()>end:raise RuntimeError('real extractor process boundary timed out')
  time.sleep(.01)
def owner_files(root,expect_locked):
 db=sqlite3.connect(str(root/'pool/reservations.sqlite'));db.execute('pragma query_only=on')
 ids=db.execute('select reservation_id from reservations').fetchall();db.close();assert len(ids)==1,ids
 paths=list((root/'pool/owners').iterdir());assert len(paths)==1,paths
 assert ids[0][0] in paths[0].name
 metadata=paths[0].stat();assert metadata.st_size==0 and metadata.st_nlink==1
 fd=os.open(paths[0],os.O_RDWR)
 try:
  try:fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB);locked=False
  except BlockingIOError:locked=True
  assert locked==expect_locked,(locked,expect_locked)
 finally:os.close(fd)
 return {'reservation_rows':len(ids),'native_owner_lock_retained':expect_locked}
results={}
for case in ('parent_sigkill','double_supervisor_death'):
 root=pathlib.Path(a.prefix+'-'+case).resolve();assert not root.exists();root.mkdir(parents=True)
 log=(root/'probe.log').open('w');parent=subprocess.Popen([str(pathlib.Path(a.example).resolve()),str(pathlib.Path(a.tool).resolve()),str(pathlib.Path(a.archive).resolve()),str(root),'single'],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
 guardian=native=None;guardian_paused=False;parent_paused=False;double_dead=False
 try:
  end=time.monotonic()+15
  while time.monotonic()<end:
   rows=processes();guards=[pid for pid,row in rows.items() if row[0]==parent.pid]
   found=[(g,pid) for g in guards for pid,row in rows.items() if row[0]==g and ' dump ' in row[2]]
   if found:guardian,native=found[0];break
   assert parent.poll() is None,'adapter finished before dump observation'
   time.sleep(.01)
  assert native is not None,'dump was not observed'
  assert not (root/'extract/RUN1/rnaa_extract_manifest.json').exists()
  # Observe a decoded record so the native-only proof covers initialized VDB
  # extraction, rather than only the interval immediately after exec.
  wait(lambda:(root/'extract/RUN1/RUN1.fastq').exists() and (root/'extract/RUN1/RUN1.fastq').stat().st_size>0)
  # Freeze the tree from its owned root downward. The unreaped Popen PID
  # protects the root; its stopped state then protects the guardian PID from
  # reaping/reuse, and a stopped guardian protects its native child's PID.
  os.kill(parent.pid,signal.SIGSTOP);parent_paused=True
  wait(lambda:processes().get(parent.pid,(None,''))[1].startswith('T'))
  rows=processes();guards=[pid for pid,row in rows.items() if row[0]==parent.pid and not row[1].startswith('Z')]
  assert len(guards)==1,'guardian exited before the freeze; retry with a fresh prefix'
  guardian=guards[0];os.kill(guardian,signal.SIGSTOP);guardian_paused=True
  wait(lambda:processes().get(guardian,(None,''))[1].startswith('T'))
  rows=processes();children=[pid for pid,row in rows.items() if row[0]==guardian and ' dump ' in row[2] and not row[1].startswith('Z')]
  assert len(children)==1,'native extraction exited before the freeze; retry with a fresh prefix'
  native=children[0]
  assert not (root/'extract/RUN1/rnaa_extract_manifest.json').exists()
  if case=='double_supervisor_death':
   os.kill(native,signal.SIGSTOP)
   wait(lambda:processes().get(native,(None,''))[1].startswith('T'))
   os.kill(guardian,signal.SIGKILL);guardian_paused=False;wait(lambda:not active(guardian))
   parent.kill();parent.wait();parent_paused=False;double_dead=True
   assert active(native),'stopped native unexpectedly exited'
   proof=owner_files(root,True)
   os.kill(native,signal.SIGKILL);wait(lambda:not active(native));double_dead=False
   owner_files(root,False)
   results[case]={'native_alone_retained_reservation':True,'phase':'after visible FASTQ output','native_exit_released_owner_lock':True,'manual_native_termination_required':True,'success_manifest_present':False}
  else:
   os.kill(guardian,signal.SIGCONT);guardian_paused=False
   started=time.monotonic();parent.kill();parent.wait();parent_paused=False
   wait(lambda:not active(native) and not active(guardian),seconds=3)
   elapsed=time.monotonic()-started;owner_files(root,False)
   results[case]={'guardian_and_native_stopped':True,'seconds_until_observed_stop':elapsed,'ownership_recoverable':True,'success_manifest_present':False}
  assert not (root/'extract/RUN1/rnaa_extract_manifest.json').exists()
 finally:
  if guardian_paused:os.kill(guardian,signal.SIGCONT)
  if parent_paused:parent.send_signal(signal.SIGCONT)
  if parent.poll() is None:parent.kill();parent.wait()
  if double_dead and active(native):os.kill(native,signal.SIGKILL)
  log.close()
print(json.dumps(results,indent=2))
