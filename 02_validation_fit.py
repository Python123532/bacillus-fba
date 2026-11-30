# 02_validation_fit.py
# fits a logistic curve to the standard-medium runs in Table 1 of Rebecchi 2018 (Biotechnol Biofuels 11:145)
# each row is (test ID, qO2 at start, qO2 at end, BD g/L, acetoin g/L)
# should get: x0 = 7.76, 95% CI [6.16, 9.37], k = 0.43, pseudo-R^2 = 0.618, inside window: YES
import numpy as np
from scipy.optimize import curve_fit

D = [("SM-5",0.4,0.2,19.7,0.2), ("SM-V3",0.5,0.2,17.5,0.0), ("SM-6",0.6,0.3,18.0,0.1),
     ("SM-2",0.7,0.4,17.6,0.0), ("SM-3",0.7,0.5,15.6,0.0), ("SM-4",1.2,0.8,17.0,0.1),
     ("SM-V2",1.5,0.6,16.8,1.4), ("SM-7",2.3,1.4,17.1,0.8), ("SM-8",2.6,1.7,18.4,1.7),
     ("SM-9",3.6,2.6,16.3,2.4), ("SM-V1",4.3,1.6,19.7,2.1), ("SM-V4",5.0,2.4,19.3,3.8),
     ("SM-V7",6.1,4.5,3.2,9.9), ("SM-V5",7.9,2.7,19.0,2.7), ("SM-10",8.4,5.2,2.0,11.0),
     ("SM-V6",9.8,4.1,7.3,10.5)]

x = np.array([d[1] for d in D])                      # qO2 at the start
y = np.array([d[4]/(d[3]+d[4]) for d in D])          # fraction of product that is acetoin

lg = lambda x, x0, k: 1/(1+np.exp(-k*(x-x0)))
p, cov = curve_fit(lg, x, y, p0=[6, 1.5], maxfev=20000)
x0, k = p; ci = 1.96*np.sqrt(np.diag(cov))[0]
r2 = 1 - np.sum((y-lg(x,*p))**2)/np.sum((y-y.mean())**2)

print(f"observed crossover x0 = {x0:.2f}  95% CI [{x0-ci:.2f}, {x0+ci:.2f}]")
print(f"steepness k = {k:.2f}   pseudo-R^2 = {r2:.3f}")
print("model predicted window: 4.25 -> 8.50")
print(f"inside window? {'YES' if 4.25 <= x0 <= 8.50 else 'NO'}")
