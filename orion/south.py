from groups import *
# southern off-plane sky, 200-400 pc, good measurements
for i in [29,30,31,32,33,34,35,36,37,38]:
 name=f'south{i}'
 try:
  get(name,f"source_id >= {i*10**17} AND source_id < {(i+1)*10**17} AND parallax BETWEEN 2.5 AND 5 AND parallax_over_error>32 AND ruwe<1.4 AND phot_g_mean_mag<16.5",True)
 except Exception as e:print(str(e)[:92])

