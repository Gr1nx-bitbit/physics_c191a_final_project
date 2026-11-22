import time, math
from search import points_narrow
t=time.time(); phi,rho,al,n=points_narrow(19,0.6-1e-9,0.6+1e-9,14.0); print(len(phi), time.time()-t)
t=time.time(); phi,rho,al,n=points_narrow(19,0.6-1e-4,0.6+1e-4,14.0); print(len(phi), time.time()-t)
