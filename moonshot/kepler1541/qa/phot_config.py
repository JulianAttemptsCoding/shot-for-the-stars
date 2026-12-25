"""Targets and paths shared by the phot_*.py checks. Ephemerides are the ones the note uses (they are re-fitted in phot_depths.py)."""
import os
SCR=__import__('os').path.expanduser('~') + r'/AppData/Local/Temp/claude/s/229317986143/scratchpad/phot_qa'
LOC=__import__('os').path.expanduser('~') + r'/OneDrive/Desktop/coding/shot-for-the-stars-moonshot/.moonshot-local/phot_qa'
QA=os.path.dirname(os.path.abspath(__file__))
BERG=__import__('os').path.expanduser('~') + r'/OneDrive/Desktop/coding/shot-for-the-stars-moonshot/.moonshot-local/berg/'
# P (d), T0 (BJD_TDB of the dip), dur = claimed full duration in hours
T={
 'Kepler-1541':dict(kic=10714072,tic=None,gaia=2131643641112197888,P=8.4069941,T0=2457934.0865,dur=1.866),
 'TOI-5761'  :dict(tic=428703516,gaia=548058859427458688, P=19.541815,T0=2459722.31075,dur=3.6),
 'TOI-5307'  :dict(tic=369477998,gaia=2581395161599229952,P=5.29799,  T0=2457943.9564, dur=1.53),
 'TOI-6493'  :dict(tic=445522339,gaia=5505926113861515392,P=3.066699, T0=2460007.949,  dur=1.49),
 'CTOI-290048573':dict(tic=290048573,gaia=6803255276634099456,P=1.483388,T0=2457938.0130,dur=0.53),
 'TIC-238067278':dict(tic=238067278,gaia=5504808387274770944,P=10.2869, T0=2459993.870, dur=2.9),
}
