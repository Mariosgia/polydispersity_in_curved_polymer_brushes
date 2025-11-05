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
from scipy.interpolate import griddata
from scipy.optimize import least_squares




def cylinder_fit(x,ben_mod,co):
    y = ben_mod/2.0*(2.0*x-co)**2
    return y

def sphere_fit(x,ben_mod,gau_mod,co):
    y = ben_mod/2.0*(2.0*x-co)**2+gau_mod*x**2
    return y







width = 3.3  
#height = width/1.4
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

##### Adding plots
gs1=GridSpec(1,1,wspace = 0.12, hspace=0.0, left=.15, bottom=0.16, right=.98, top=.97)
ax11 = plt.subplot(gs1[0,0])






#Importing data
pattern = '../results/melt_poly/schulz*/runs_details.dat'

files = glob.glob(pattern)



rang=0.1 #Range of value -rang to rang of H values used for fitting
hh_rang=np.arange(-rang,rang+0.005,0.005)

hh1=np.array([0.1,0.05,0,-0.1,1])





dws = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]



sorted_data = sorted(zip(dws, files, geos), key=lambda k: k[0], reverse=True)
sorted_dws, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
geos, files,dws  = zip(*sorted_data)



data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
free_energies=[i[:,5] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]











axes=[ax11]

for label in ax11.get_yticklabels():
    label.set_visible(True)

for label in ax11.get_xticklabels():
    label.set_visible(True)

ax11.set_xlabel(r"$(aN_{a})/R$")
ax11.set_ylabel(r"$F/(Ak_{B}T(aN_{a})\Bar{\phi}_{melt})$")

#ax11.legend(frameon=False,loc='center',bbox_to_anchor=(.85,0.88))





sigmas=[1,2,3]
chosen_dws=dws
#print(chosen_dws)






ben_mod_cyl=[]
co_cyl=[]
ben_mod_sphere=[]
gau_mod=[]
co_sphere=[]
dw_sphere=[]
dw_cyl=[]
sig_sphere=[]
sig_cyl=[]
std_par=[]

lower_bounds = [-np.inf, -np.inf, -np.inf]  # Lower bounds for each parameter
upper_bounds = [np.inf, np.inf, np.inf]  # Upper bounds for each parameter
bounds = (lower_bounds, upper_bounds)
for m in range(0,len(chosen_dws)):
    chosen_dw=chosen_dws[m]
    for i in range(0,len(data)):

        if (dws[i]==chosen_dw ) and (geos[i]==1) :  
            

            sig=sigs[i]
            thickness_h=thickness[i]
            free_energy=free_energies[i]
            eez=eezs[i]
            hh=hhs[i]
            kk=kks[i]
            conv=convs[i]
            indices=np.arange(0,len(hh))

            indices_all = indices[ (( (hh>=0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) ) ] 

            common_elements = [any(np.isclose(elem, hh_rang, atol=1e-6)) for elem in hh]
            indices = indices[ (( (hh>=0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) ) & (common_elements)  ] #Rejecting unconverged/incorrect data
               
            


            hh_all=hh[indices_all]
            free_energy_all=free_energy[indices_all]
            sig_all=sig[indices_all]

            f_hh=hh[indices]
            f_free_energy=free_energy[indices]
            f_kk=kk[indices]
            f_sig=sig[indices]
            f_thickness=thickness_h[indices]

            
            #Applying cut for the values needed to be used
            f_kk=f_kk[(f_hh<=rang) & (f_hh>=-rang)]
            f_sig=f_sig[(f_hh<=rang) & (f_hh>=-rang)]
            f_thickness=f_thickness[(f_hh<=rang) & (f_hh>=-rang)]
            f_free_energy=f_free_energy[(f_hh<=rang) & (f_hh>=-rang)]
            f_hh=f_hh[(f_hh<=rang) & (f_hh>=-rang)]


            print("dw " +str(dws[i]) + " geo " +str(geos[i]))
            ddw=dws[i]
            for j in range(0,len(sigmas)):

                sig_temp=sigmas[j] #Reference sigma
                
                aas=np.power(sig_temp/f_sig,2.0)
                aas_all=np.power(sig_temp/sig_all,2.0)

                hhaNa_all=hh_all*np.power(1.0/aas_all,0.5)
                y_all=free_energy_all*np.power(aas_all,1.5)
                
                hhaNa=f_hh*np.power(1.0/aas,0.5)
                y=f_free_energy*np.power(aas,1.5)
                
                if geos[i]==1:
                    dw_sphere.append(dws[i])
                    sig_sphere.append(sig_temp)

                    
                    parameters, covariance = curve_fit(sphere_fit, hhaNa, y,maxfev=100000,bounds=bounds,ftol=1e-6, xtol=1e-6)
        



                    
                    std_par.append(np.sqrt(np.diag(covariance)))
            
                    xx=np.arange(-1,5+0.01,0.01)
                    yy=sphere_fit(xx,parameters[0],parameters[1],parameters[2])

                    norm=yy[abs(xx)<=0.000001]

                    lab=r'$\sigma /( a\Bar{\phi}_{melt}) =$  '+str(sig_temp) 
                    ax11.plot(xx,yy-norm,label=lab)
                    ax11.scatter(hhaNa_all[::1],y_all[::1]-norm,s=1)

                    ben_mod_sphere.append(parameters[0])
                    gau_mod.append(parameters[1])
                    co_sphere.append(parameters[2])

    ax11.set_xlim(-0.2,0.2)
    ax11.set_ylim(-10,10)
    plt.savefig("temp/free_energies_melt_dw_"+str(ddw)+".pdf")
    ax11.cla()  



######################
#### Printing plot ###
######################

#plt.savefig("free_energies_melt.pdf")
