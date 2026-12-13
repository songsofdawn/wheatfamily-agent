from base import *
import numpy as np
pack={}
for x in rows(P/'Spatial_Null_Model_Results.tsv'):
 k=x['family']+x['mode']+x['stat']
 v=np.load(C/(k+'.npy'),allow_pickle=False)
 assert v.shape==(99999,) and v.max()<=int(x['n']) and v.min()>=0
 pack[k]=v.astype(np.uint16)
np.savez_compressed(P/'data/main_draws.npz',**pack)
