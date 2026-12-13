import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

LAMBDA_E = LAMBDA_I = 0.5
E0 = I0 = 0.5
PERIOD = 4.0
SAFETY_LIMIT = 50.0

def square_polarity(x, phase=0.0):
    return 1.0 if ((x/PERIOD + phase/(2*np.pi)) % 1.0) < 0.5 else -1.0

def simulate(phi, horizon=80.0):
    edges = {0.0, float(horizon)}
    for n in range(-4, int(2*horizon/PERIOD)+6):
        for edge in (n*PERIOD/2, n*PERIOD/2-phi*PERIOD/(2*np.pi)):
            if 0 < edge < horizon:
                edges.add(float(edge))
    y=np.array([E0,I0],dtype=float)
    rows=[]
    for a,b in zip(sorted(edges)[:-1],sorted(edges)[1:]):
        mid=(a+b)/2
        se=square_polarity(mid,0)
        si=square_polarity(mid,phi)
        def rhs(x,y):
            e,i=y
            return [-LAMBDA_I*si*i*e*e, LAMBDA_E*se*e*i*i]
        def event(x,y):
            return SAFETY_LIMIT-max(y)
        event.terminal=True
        event.direction=-1
        sol=solve_ivp(rhs,(a,b),y,method="DOP853",rtol=1e-10,atol=1e-12,
                      dense_output=True,events=event,max_step=(b-a)/30)
        ts=np.linspace(a,sol.t[-1],max(3,int((sol.t[-1]-a)*20)+1))
        vals=sol.sol(ts)
        rows.extend(zip(ts,vals[0],vals[1],np.full(len(ts),se),np.full(len(ts),si)))
        y=sol.y[:,-1]
        if sol.status==1 or max(y)>=SAFETY_LIMIT:
            break
    df=pd.DataFrame(rows,columns=["x","E","I","sigma_E","sigma_I"])
    df["EI"]=df.E*df.I
    df["log_I_over_E"]=np.log(df.I/df.E)
    return df

if __name__=="__main__":
    for deg in (0,45,90,135,180):
        d=simulate(np.deg2rad(deg))
        print(deg, d.iloc[-1][["x","E","I","EI"]].to_dict())
