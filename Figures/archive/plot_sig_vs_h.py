import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
from matplotlib import ticker as mticker
from matplotlib.ticker import LogLocator, MultipleLocator
import glob
import re

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Importing data
pattern = '../results/schulz_zimm/schulz*/runs_details.dat'
files = glob.glob(pattern)




dws = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]

sorted_data = sorted(zip(dws, files, geos), key=lambda k: k[0], reverse=True)
sorted_dws, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
geos, files,dws  = zip(*sorted_data)



data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]



width = 3.5  
#height = width/1.4
height = width/2.0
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
gs1=GridSpec(2,3,wspace = 0.3, hspace=0., left=.16, bottom=0.15, right=.95, top=.95)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1], sharey=ax11)
ax13 = plt.subplot(gs1[0,2], sharey=ax11)

ax21 = plt.subplot(gs1[1,0], sharex=ax11)
ax22 = plt.subplot(gs1[1,1], sharex=ax12, sharey=ax21)
ax23 = plt.subplot(gs1[1,2], sharex=ax13, sharey=ax21)

#ax11 = plt.subplot(gs1[0,0])
#ax12 = plt.subplot(gs1[0,1] )
#ax13 = plt.subplot(gs1[0,2])

#ax21 = plt.subplot(gs1[1,0])
#ax22 = plt.subplot(gs1[1,1])
#ax23 = plt.subplot(gs1[1,2])

axes=[ax11,ax12,ax13,ax21,ax22,ax23]

for label in ax11.get_yticklabels():
    label.set_visible(True)
for label in ax12.get_yticklabels():
    label.set_visible(False)
for label in ax13.get_yticklabels():
    label.set_visible(False)
for label in ax12.get_xticklabels():
    label.set_visible(False)
for label in ax13.get_xticklabels():
    label.set_visible(False)
for label in ax22.get_yticklabels():
    label.set_visible(False)
for label in ax23.get_yticklabels():
    label.set_visible(False)
for label in ax11.get_xticklabels():
    label.set_visible(False)

for label in ax21.get_yticklabels():
    label.set_visible(True)
for label in ax21.get_xticklabels():
    label.set_visible(True)
for label in ax22.get_xticklabels():
    label.set_visible(True)
for label in ax23.get_xticklabels():
    label.set_visible(True)



ax11.tick_params(
    axis='both',          # changes apply to the x-axis
    which='both',      # both major and minor ticks are affected
    bottom=True,      # ticks along the bottom edge are off
    top=False,         # ticks along the top edge are off
    labelbottom=False)  # labels along the bottom edge are off

ax11.set_ylabel(r"$h/(a N_{a})$")
ax21.set_ylabel(r"$h/(a N_{a})$")
ax21.set_xlabel(r"$\sigma w / a$")
ax22.set_xlabel(r"$\sigma w / a$")
ax23.set_xlabel(r"$\sigma w / a$")


for i in range(0,len(axes)):
    axes[i].set_xscale('log')
    axes[i].set_yscale('log')


ref_rrs_convex=np.array([0.2,1.0,5000]) #0 Is for planar
ref_rrs_concave=np.array([-1.0,-2.0,-5000]) #0 Is for planar

cl=[(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)]

for i in range(0,len(data)):

    if (dws[i]==2.0 or dws[i]==1.2 or dws[i]==1.02 ) and geos[i] == 1:  

        sig=sigs[i]
        thickness_h=thickness[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))
 
        indices = indices[ (( (hh>0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) )  ]
        fg=1




        f_hh=hh[indices]
        f_kk=kk[indices]
        f_sig=sig[indices]
        f_thickness=thickness_h[indices]


        for k in range(0,2):
            if k==0:
                ref_rrs=ref_rrs_convex
            elif k==1:
                ref_rrs=ref_rrs_concave
            for j in range(0,len(ref_rrs)):

                aas=np.power(fg*ref_rrs[j]*f_hh,2)
                sig_new=np.power(aas,1.5)*f_sig
                thickness_new=f_thickness*np.power(aas,0.5)
                
    #            print("max A " + str(np.max(aas)) + " min A " + str(np.min(aas)))
                sorted_arrays = sorted(zip(sig_new, thickness_new,f_hh), key=lambda sig_new: sig_new[0])
                x, y, hh_new = zip(*sorted_arrays)

                x=np.array(x)
                y=np.array(y)
                hh_new=np.array(hh_new)

                lab=r"$R / (aN_{a})$ = " +str(ref_rrs[j])
                
                temp_x=x

                line='-'
                cl=np.array(cl)
                if k==0:
                    x=x[(hh_new>=0)]
                    y=y[(hh_new>=0)]
                elif k==1:   
                    x=x[(hh_new<=0)]
                    y=y[(hh_new<=0)]
    

                if abs(ref_rrs[j])<100 and k==0 :
                    x=x[::8]
                    y=y[::8]

                if abs(ref_rrs[j])<100 and k==1 and dws[i]!=2.0 :
                    x=x[::4]
                    y=y[::4]

                
                if dws[i]==1.02:
                    if k==0:
                        ax11.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax11.plot(x,y,label=lab , c=cl[j])
                    elif k==1:   
                        ax21.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax21.plot(x,y,label=lab , c=cl[j])
                elif dws[i]==1.2:

                    if k==0:
                        ax12.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax12.plot(x,y,label=lab , c=cl[j])
                    elif k==1:   
                        ax22.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax22.plot(x,y,label=lab , c=cl[j])

                elif dws[i]==2.0:
                    if k==0:
                        ax13.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax13.plot(x,y,label=lab , c=cl[j])
                    elif k==1:   
                        ax23.scatter(x,y,label=lab , c=cl[j],s=0.5) 
                        ax23.plot(x,y,label=lab , c=cl[j])


#        parameters, covariance = curve_fit(poly_fit, x, y)

#        fit_x=np.arange(-1,7,0.01)
#        fit_y = poly_fit(fit_x, parameters[0],parameters[1],parameters[2],parameters[3])

        
 
#        ax11.scatter(x,y,label=lab+" dw = " +str(dws[i]),s=0.2)
#        ax11.plot(fit_x,fit_y)

      





#for i in range(0,len(axes)):
#    axes[i].set_xlim(1e-2,5)

#ax13.legend(frameon=False, loc='center',bbox_to_anchor=(.25,0.25))
ax21.set_xlim(1e-2, 10)

ax11.set_ylim(1e-1,5)
ax12.set_xlim(1e-2,10)
ax13.set_xlim(1e-2,10)
ax21.set_ylim(1e-1,5)

#ax11.xaxis.set_minor_locator(mticker.LogLocator(numticks=5, subs="auto"))
#ax12.xaxis.set_minor_locator(mticker.LogLocator(numticks=5, subs="auto"))
#ax13.xaxis.set_minor_locator(mticker.LogLocator(numticks=5, subs="auto"))


# Customize the tick locators
#x_major_locator = LogLocator(base=10.0, subs=[1.0])
#x_minor_locator = LogLocator(base=10.0, subs=np.arange(2, 10) * 1.0)


major_ticks = [10**(-2),10**(-1), 1,10] 
tick_labels= [ r'$10^{-2}$',r'$10^{-1}$', '1', '10']
ax21.set_xticks(major_ticks)
ax12.set_xticks(major_ticks)
ax21.set_xticklabels(tick_labels)
ax12.set_xticklabels(tick_labels)

major_ticks = [10**(-1), 1] 
tick_labels= [ r'$10^{-1}$', '1']
ax11.set_yticks(major_ticks)

major_ticks = [10**(-2),10**(-1), 1,10] 
tick_labels= [ r'$10^{-2}$',r'$10^{-1}$', '1', '10']

ax13.set_xticks(major_ticks)
ax13.set_xticklabels(tick_labels)
######################
#### Printing plot ###
######################

plt.savefig("sig_vs_h.pdf")
