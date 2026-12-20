from clock_test import *
from matplotlib import pyplot as plt
def main():
    s=pd.read_csv(HERE/'prior_screen.csv').iloc[15]
    fig,axes=plt.subplots(2,2,figsize=(7,7.7))
    fig.subplots_adjust(left=.055,right=.945,top=.835,bottom=.11,wspace=.09,hspace=.14)
    fig.text(.055,.942,'Where the two signals peak',fontsize=20,weight='bold',color='#132c42')
    fig.text(.055,.897,'TESS observations of pair 15   /   Predicted positions marked by rings',fontsize=10)
    for r,sec in enumerate([37,64]):
        d=np.load(ASSETS/f'bin15_{sec}.npz')
        t=d['t']
        mat=[d['nuis']]
        for p in [s.p1,s.p2]:
            for k in (1,2):
                a=2*np.pi*k*t/p
                mat.append(np.column_stack((np.cos(a),np.sin(a))))
        coef=np.linalg.lstsq(np.column_stack(mat),d['y'],rcond=None)[0][-8:]
        for c,ax in enumerate(axes[r]):
            v=np.hypot(*coef[c*4:c*4+2]).reshape(11,11)
            ax.imshow(v,origin='lower',cmap='magma',interpolation='nearest')
            for side,(x,y) in enumerate(d['pos']):
                ax.scatter(x,y,s=180,facecolor='none',edgecolors='#75fff0',linewidths=1.8)
                ax.text(x,y+.65,'AB'[side],ha='center',fontsize=11,color='#90fff4',weight='bold')
            ax.text(.04,.90,f'Sector {sec}',transform=ax.transAxes,color='white',fontsize=10)
            if r==0:ax.set_title(['4.384 days','6.584 days'][c],fontsize=13)
            ax.set_axis_off()
    fig.text(.055,.054,'Each panel shows fitted brightness amplitude on its own scale. Brighter pixels vary more.',size=9)
    fig.text(.055,.031,'Positions rotate with the camera. The stars are about two pixels apart. NASA TESS / MAST.',size=9)
    fig.savefig(HERE/'tess-positions.png',dpi=130)
if __name__=='__main__':main()
