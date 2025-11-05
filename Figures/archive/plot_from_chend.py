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
from scipy.interpolate import interp1d
from scipy.misc import derivative
from scipy.signal import savgol_filter

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Plotting parameters
width = 3.5  
height = width/2
fig = plt.figure(constrained_layout=False, dpi=300)
fig.set_size_inches(width, height)


plt.rc('font', family='sans-serif', size=8)
plt.rc('text', usetex=True)
plt.rc('mathtext',fontset='dejavusans')
plt.rc('xtick', labelsize=8)
plt.rc('ytick', labelsize=8)
plt.rc('axes', labelsize=8)
plt.rc('legend', fontsize=5.,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'


##### Adding plots
gs1=GridSpec(1,2,wspace = 0.4, hspace=0.24, left=.12, bottom=0.21, right=.975, top=.98)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])


axes=[ax11,ax12]




ax11.set_ylabel(r"$\epsilon(z)(a\langle N \rangle)/\sigma$")
ax12.set_ylabel(r"$P(N/\langle N \rangle)$")

ax11.set_xlabel(r"$z / (a\langle N \rangle)$")
ax12.set_xlabel(r"$N/\langle N \rangle$")




#Importing data
files_properties= '../results/from_chend/properties.dat'
files_details= '../results/from_chend/details.dat'


chosen_rrs_convex=0.1

sig_ref_convex=1.0 #Reference sigma


pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]

prop=np.loadtxt(files_properties,skiprows=0)
details=np.loadtxt(files_details,skiprows=0)

sig=details[0]
conv=details[6]
hh=details[8]
kk=details[9]
error_perc=details[11]

sigwovera=np.power(hh*chosen_rrs_convex,3)

aa=np.power(sigwovera/sig,2.0/3.0)

z=prop[:,2]
eps=prop[:,8]
nn=prop[:,4]
rhs=prop[:,7]
pn=prop[:,10]


nav=np.trapz(pn*nn, nn) # <N>/N_{a}
print(nav)
pn=pn*nav
nn=nn/nav
eps=eps*nav
z=z/nav
#pn_py = np.gradient(rhs, nn)




cl=(0, 0, 1,0.7)
z=z*np.power(sigwovera,1.0/3.0)
eps=eps*np.power(sigwovera,-1.0/3.0)

ax11.plot(z,eps,linestyle='-',linewidth=2.0,c=cl)
ax12.plot(nn,pn,linestyle='-',linewidth=2.0,c=cl)

print("norm of eps " +str(np.trapz(eps, z)))
print("norm of pn " +str(np.trapz(pn, nn)))


ax12.set_xticks(np.arange(0,3.0,1))

######################
#### Printing plot ###
######################

plt.savefig("from_chend.pdf")
