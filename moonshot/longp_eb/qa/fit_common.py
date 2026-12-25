"""Shared pieces: star list, Kepler solver, RV model. Written from scratch; imports nothing from the project."""
import numpy as np, pandas as pd, os
ROOT=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')); LOC=os.path.join(ROOT,'.moonshot-local','longp_fit')
QA=os.path.dirname(os.path.abspath(__file__))
# Gaia DR4 id, TIC, period quoted in the note (only used as a starting value)
STARS=[('2996021717990627328',46744354,43.062),('5194904540995596544',389013422,39.543),('2701727810087638016',466336052,32.139),('3192336529831629056',34308477,49.317),
       ('5004789157961968640',115944079,30.478),('5028374919329160320',67669587,70.09),('1432286209266157696',198362901,36.162),('5089212645744372992',149847663,31.547)]
T0RV=2455197.5   # obs_time_rv = BJD(TCB) - 2455197.5
def kepler(M,e):
    """eccentric anomaly, Newton with a safe start, vectorised"""
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)/(1-np.sin(M+e)+np.sin(M)+1e-9) if e>.7 else M+e*np.sin(M)
    E=np.where(np.abs(E)>np.pi,np.sign(M)*np.pi*.999,E)
    for _ in range(60):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); d=np.clip(d,-1,1); E=E-d
        if np.max(np.abs(d))<1e-12: break
    return E
def true_anom(M,e): E=kepler(M,e); return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
def M_of_nu(nu,e): E=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2)); return E-e*np.sin(E)
def rv(t,P,Tc,K,e,w,g):
    """star velocity; w = argument of periastron of the STAR (radians); Tc = companion in front of the star (nu+w=90 deg)"""
    M0=M_of_nu(np.pi/2-w,e); nu=true_anom(2*np.pi*(t-Tc)/P+M0,e); return g+K*(np.cos(nu+w)+e*np.cos(w))
def tperi_to_tc(P,Tp,e,w): return Tp+P*M_of_nu(np.pi/2-w,e)/(2*np.pi)
def tc_to_ts(P,Tc,e,w):
    """time of companion BEHIND the star (nu+w=270 deg) that follows Tc"""
    return Tc+P*(np.mod(M_of_nu(-np.pi/2-w,e)-M_of_nu(np.pi/2-w,e),2*np.pi))/(2*np.pi)
def load_rv(f=None):
    d=pd.read_csv(f or os.path.join(LOC,'epoch_rv8.csv'),dtype={'source_id':str,'transit_id':str}); d['t']=d.obs_time_rv+T0RV; d['v']=d.radial_velocity; d['s']=d.radial_velocity_error
    d['ok']=(d.rv_validity_flag.astype(str).str.lower()=='true')&(d.rv_outlier_condition.fillna(0)==0)&np.isfinite(d.v)&np.isfinite(d.s)&(d.s>0); return d.sort_values(['source_id','t'])
