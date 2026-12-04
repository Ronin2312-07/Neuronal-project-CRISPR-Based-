from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
exe=ROOT/'neuron'
subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'model.cpp'),'-o',str(exe)],check=True)
conditions=[('Figure 3 control',15,5),('Reduced calcium',5,5),('Reduced SK',15,2.5)]
fig,axes=plt.subplots(len(conditions),3,figsize=(12,8),layout='constrained')
rows=[]
for i,(name,gca,gsk) in enumerate(conditions):
    path=OUT/f'condition_{i}.csv'
    subprocess.run([str(exe),str(gca),str(gsk),'.001','.01',str(path),'255','6000'],check=True)
    data=np.loadtxt(path,delimiter=',',skiprows=1)
    times=np.array([float(s) for s in Path(str(path)+'.spikes').read_text().splitlines()])
    intervals=np.diff(times)
    cv=np.std(intervals)/np.mean(intervals) if len(intervals)>=2 else float('nan')
    hz=len(times)/4
    rows.append([name,gca,gsk,len(times),hz,cv])
    axes[i,0].plot(data[:,0]/1000,data[:,1],lw=.8)
    axes[i,0].set(ylabel=f'{name}\nVoltage (mV)',xlabel='Time (s)')
    axes[i,1].plot(data[:,0]/1000,data[:,2],lw=.8,color='tab:green')
    axes[i,1].set(ylabel='Ca concentration (µM)',xlabel='Time (s)')
    if len(intervals): axes[i,2].hist(intervals,bins=15)
    else: axes[i,2].text(.5,.5,'No measurable intervals',ha='center',transform=axes[i,2].transAxes)
    axes[i,2].set(xlabel='Interspike interval (ms)',ylabel='Count')
    axes[i,2].set_title(f'{hz:.2f} Hz; CV {cv:.3f}')
fig.suptitle('Iyer et al. 2017 — attempted independent reconstruction')
fig.savefig(OUT/'reconstruction.png',dpi=170)
with (OUT/'summary.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['condition','gCa_mS_cm2','gSK_mS_cm2','spikes','rate_hz','ISI_CV']);w.writerows(rows)
