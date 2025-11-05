import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
from matplotlib import ticker as mticker
import matplotlib.ticker 
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import glob
import re

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Importing data
pattern = '../results/single_step_uniform/uniform*/runs_details.dat'

files = glob.glob(pattern)




nmin = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
nmax = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[2]) for i in files]

sorted_data = sorted(zip(nmin, files, geos), key=lambda k: k[0], reverse=True)
sorted_nmin, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_nmin), key=lambda k: k[0], reverse=True)
geos, files,nmin  = zip(*sorted_data)

nmin=np.array(nmin)
dws=1.0/3.0*(4.0-2*nmin + np.power(nmin,2))

data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]
error_percs=[i[:,16] for i in data]


width = 3.5  

height = width/1.6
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





##### Adding plots
gs1=GridSpec(1,2,wspace = 0.32, hspace=0.0, left=.15, bottom=0.22, right=.975, top=.95)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])





############################
##### Plotting first row ###
############################


axes=[ax11,ax12]

for label in ax11.get_yticklabels():
    label.set_visible(True)
for label in ax12.get_yticklabels():
    label.set_visible(True)



for label in ax11.get_xticklabels():
    label.set_visible(True)
for label in ax12.get_xticklabels():
    label.set_visible(True)



ax11.set_ylabel(r"$h_{EEZ}/(aN_{a})$")
ax12.set_ylabel(r"$h_{EEZ}/h$",labelpad=-8)
ax11.set_xlabel(r"$\sigma w / a$")
ax12.set_xlabel(r"$\sigma w / a$")


for i in range(0,len(axes)):
    axes[i].set_xscale('log')
    axes[i].set_yscale('log')


ref_rrs_convex_sphere=0.1
ref_rrs_convex_cylinder=0.1

cl=[(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)]
pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]
j_sph=-1
j_cyl=-1
for i in range(0,len(data)):#for i in range(0,len(axes)):





    sig=sigs[i]
    thickness_h=thickness[i]
    eez=eezs[i]
    hh=hhs[i]
    kk=kks[i]
    conv=convs[i]
    error_perc=error_percs[i]
    indices=np.arange(0,len(hh))
    
    indices = indices[ (  (hh>0) & (conv<1e-6) & (eez>0) & (error_perc==0.0) )  ]

    if geos[i]==1:
        fg=1
        rr=ref_rrs_convex_sphere
        j_sph+=1
        line='solid'
    elif geos[i]==0:
        fg=2
        rr=ref_rrs_convex_cylinder
        j_cyl+=1
        line='dashed'

    lab=r'$ N_{w} /N_{a}$= ' +str(round(dws[i],2)) 
    f_hh=hh[indices]
    

    f_kk=kk[indices]
    f_sig=sig[indices]
    f_thickness=thickness_h[indices]
    f_eez=eez[indices]




    aas=np.power(fg*rr*f_hh,2)
    sig_new=np.power(aas,1.5)*f_sig
    f_eez=f_eez*np.power(aas,0.5)
    f_thickness=f_thickness*np.power(aas,0.5)

#    print(np.sort(np.array(f_hh))[20:50])
#    print(np.sort(np.array(sig_new))[20:50])
    
#            print("max A " + str(np.max(aas)) + " min A " + str(np.min(aas)))
    sorted_arrays = sorted(zip(sig_new, f_eez,f_eez/f_thickness), key=lambda sig_new: sig_new[0])
    x, y ,yy = zip(*sorted_arrays)

    x=np.array(x)
    y=np.array(y)
    yy=np.array(yy)
    if geos[i]==1:
        ax11.scatter(x,y,c=cl[j_sph],label=lab ,s=2,marker='o') 
        ax12.scatter(x,yy,c=cl[j_sph],label=lab ,s=2,marker='o') 
#    if geos[i]==0:
#        ax11.scatter(x,y,c=cl[j_cyl],label=lab,s=2, marker='^') 




xx=np.arange(0,1e4+1,0.001)
zz=np.power(xx,1.0/3.0)
ax11.plot(xx,zz,c=(1,0,0,1))
ax12.plot(xx,zz,c=(1,0,0,1))

ax11.legend(frameon=False, loc='center',bbox_to_anchor=(.60,0.12))
#ax12.legend(frameon=False, loc='center',bbox_to_anchor=(.58,0.155))
ax11.set_xlim(1e-3, 1000)
ax12.set_xlim(1e-3, 1000)
ax11.set_ylim(1e-3, 2)
ax12.set_ylim(5e-2, 2)

x_major = matplotlib.ticker.LogLocator(base = 10.0, numticks = 4)
ax11.xaxis.set_major_locator(x_major)
ax12.xaxis.set_major_locator(x_major)
x_minor = matplotlib.ticker.LogLocator(base = 10.0, subs = np.arange(1.0, 10.0) * 0.1, numticks = 10)
ax11.xaxis.set_minor_locator(x_minor)
ax11.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax12.xaxis.set_minor_locator(x_minor)
ax12.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

######################
#### Printing plot ###
######################

plt.savefig("eez.pdf")


