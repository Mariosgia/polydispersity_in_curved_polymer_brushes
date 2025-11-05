import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
import glob
import re

#def poly_fit(x, a,b,c,d ):
#    y = a+
#    return y


#Importing data
pattern = '../results/schulz_zimm/schulz*/runs_details.dat'
files = glob.glob(pattern)




dws = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]

sorted_data = sorted(zip(dws, files, geos), key=lambda k: k[0], reverse=True)
sorted_dws, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
geos, files,dws  = zip(*sorted_data)

#sorted_arrays = sorted(zip(x, y,hh), key=lambda x: x[0])

data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]



width = 3.5  
height = width/1.4
fig = plt.figure(constrained_layout=False, dpi=300)
fig.set_size_inches(width, height)


plt.rc('font', family='sans-serif', size=8)
plt.rc('text', usetex=True)
plt.rc('mathtext',fontset='dejavusans')
plt.rc('xtick', labelsize=8)
plt.rc('ytick', labelsize=8)
plt.rc('axes', labelsize=8)
plt.rc('legend', fontsize=7,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'
#fig.text(0.132, 0.6 ,r'\bf{(a) }', horizontalalignment='left', verticalalignment='center')
#fig.text(0.58, 0.6 ,r'\bf{(b) }', horizontalalignment='left', verticalalignment='center')
#fig.text(0.898, 0.44 ,r'\bf{(c) }', horizontalalignment='left', verticalalignment='center')
#End of plotting parameters




##### Adding plots
gs1=GridSpec(1,1,wspace = 0.27, hspace=0.31, left=.14, bottom=0.15, right=.95, top=.95)


ax11 = plt.subplot(gs1[0,0])



for label in ax11.get_yticklabels():
    label.set_visible(True)
for label in ax11.get_xticklabels():
    label.set_visible(True)

ax11.tick_params(
    axis='both',          # changes apply to the x-axis
    which='both',      # both major and minor ticks are affected
    bottom=True,      # ticks along the bottom edge are off
    top=False,         # ticks along the top edge are off
    labelbottom=True)  # labels along the bottom edge are off

ax11.set_xlabel(r"$h/R$")
ax11.set_ylabel(r"$(\frac{h}{a N_{a}})(\frac{\sigma w}{a} )^{-1/3}  $")
#ax11.set_xscale('log')
#ax11.set_xscale('log')

epsilon=0.00001
for i in range(0,len(data)):
    if dws[i]==2.0 or dws[i]==1.2 or dws[i]==1.02 :

        sig=sigs[i]
        thickness_h=thickness[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))
        


        if geos[i] == 1:

            lab="sphere "
            indices = indices[ ( (hh>=0) & (conv<1e-6) | ( (hh<0) & (-hh<1.0/(thickness_h+epsilon)) & (eez==0)  & (conv<1e-6) ) )  ]
            


        elif geos[i] == 0:

            lab="cylinder "
            indices = indices[ ( (hh>=0) & (conv<1e-6) | ( (hh<0) & (-hh<1.0/(thickness_h+epsilon)) & (eez==0)  & (conv<1e-6) ) )  ]
        

        f_hh=hh[indices]
        f_kk=kk[indices]
        f_sig=sig[indices]
        f_thickness=thickness_h[indices]

#        print( str(geos[i])+ " "+  str(dws[i])+ " "+str(np.min(f_hh))+" "+str(np.max(f_hh)) )
        y=np.power(f_sig,-1.0/3.0)*f_thickness
        if geos[i] == 1:
            x=f_thickness*f_hh
        elif geos[i] == 0:   
            x=f_thickness*2*f_hh   




        sorted_arrays = sorted(zip(x, y,hh), key=lambda x: x[0])
        x, y, hh = zip(*sorted_arrays)



#        parameters, covariance = curve_fit(poly_fit, x, y)

#        fit_x=np.arange(-1,7,0.01)
#        fit_y = poly_fit(fit_x, parameters[0],parameters[1],parameters[2],parameters[3])
        if geos[i]==0:
            line='--' 
        else:
            line='-'
        if dws[i]==1.02:
            cl=(0, 0, 1,1)
        elif dws[i]==1.2:
            cl=(0.004, 0.522, 0.039,1)
        elif dws[i]==2.0:
            cl=(1, 0.659, 0,1)


        ax11.plot(x,y,label=lab+r"$ N_{w}/N_{a}$ = " +str(dws[i]), linestyle=line,c=cl)  
#        ax11.scatter(x,y,label=lab+" dw = " +str(dws[i]),s=0.2)
#        ax11.plot(fit_x,fit_y)

      






ax11.legend(frameon=False, loc='center',bbox_to_anchor=(.75,0.75))
ax11.set_xlim(-1.25,5.0)



######################
#### Printing plot ###
######################

plt.savefig("hsig_Vs_hoverR.pdf")
