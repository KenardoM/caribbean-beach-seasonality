import os, tempfile
import sys, numpy as np, pandas as pd
sys.path.insert(0,'code'); import cs_common as cs
rng=np.random.default_rng(3)
# sensor S2: winter only (Oct-Mar), sensor L: all year with +6 m offset, sensor R: all year, -10 m, noisier
def times(freq, months=None, start="2016-01-01"):
    t=pd.date_range(start,"2025-12-31",freq=freq,tz="UTC")
    return t[t.month.isin(months)] if months else t
tS=times("5D",[10,11,12,1,2,3]); tL=times("8D"); tR=times("12D")
truth=lambda t: 4*np.cos(2*np.pi*cs.decimal_years(t) - 2*np.pi*(((9.5-1)/12+0.5)%1))
y=np.r_[truth(tS)+rng.normal(0,4,len(tS)), truth(tL)+6+rng.normal(0,6,len(tL)), truth(tR)-10+rng.normal(0,9,len(tR))]
g=np.r_[["S2"]*len(tS),["L"]*len(tL),["R"]*len(tR)]
t=np.r_[cs.decimal_years(tS),cs.decimal_years(tL),cs.decimal_years(tR)]
f,off=cs.harmonic_fit_groups(t,y,g)
print(f"A1={f.A1:.2f} month={f.month_min1:.2f} offsets={ {k:round(v,1) for k,v in off.items()} }")
assert abs(f.A1-4)<0.8 and abs(f.month_min1-9.5)<0.7 and abs((off['L']-off['S2'])-6)<1.5 and abs((off['R']-off['S2'])+10)<2
# S2 winter-only alone cannot constrain: check bootstrap runs
bs=cs.block_bootstrap_groups(t,y,g,n_boot=100); print(bs.describe().round(2).loc[['mean','std']])
print("GROUP FIT TEST PASSED")
