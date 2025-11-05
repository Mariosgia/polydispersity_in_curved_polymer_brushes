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


#Plotting parameters
width = 3.5  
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
plt.rc('legend', fontsize=5.,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'


##### Adding plots
gs1=GridSpec(2,3,wspace = 0.25, hspace=0.24, left=.10, bottom=0.15, right=.975, top=.98)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])
ax13 = plt.subplot(gs1[0,2])

ax21 = plt.subplot(gs1[1,0])
ax22 = plt.subplot(gs1[1,1])
ax23 = plt.subplot(gs1[1,2])

axes=[ax11,ax21,ax12,ax22,ax13,ax23]




ax11.set_ylabel(r"$\epsilon(z)(aN_{a})/\sigma$")
ax21.set_ylabel(r"$\epsilon(z)(aN_{a})/\sigma$")

ax21.set_xlabel(r"$z / (aN_{a})$")
ax22.set_xlabel(r"$z / (aN_{a})$")
ax23.set_xlabel(r"$z / (aN_{a})$")



#Importing data
files_dw_20_properties= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/properties.dat' 
files_dw_12_properties= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/properties.dat'
files_dw_102_properties= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/properties.dat'

files_dw_20_details= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/details.dat'
files_dw_12_details= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/details.dat'
files_dw_102_details= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/details.dat'

files_properties=[files_dw_20_properties,files_dw_12_properties,files_dw_102_properties]
files_details=[files_dw_20_details,files_dw_12_details,files_dw_102_details]

run_details_dw_20="../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/runs_details.dat"
run_details_dw_12="../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/runs_details.dat"
run_details_dw_102="../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/runs_details.dat"

run_details_names=[run_details_dw_20,run_details_dw_12,run_details_dw_102]

chosen_rrs_convex=[0.1,1.0,20000]
chosen_rrs_concave=[-1,-2,-10000]


sig_ref_convex=1.0 #Reference sigma
sig_ref_concave=0.02 #Reference sigma

pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]

for i in range(0,3):

    #We need to find first the file from available data which is closer to chosen_rrs_* 
    data_run_details_nam=run_details_names[i]
    data_run_details=np.loadtxt(data_run_details_nam,skiprows=1)

    sigs_run_details=data_run_details[:,0]
    hhs_run_details=data_run_details[:,13]
    kks_run_details=data_run_details[:,14]
    conv=data_run_details[:,8]
    eez=data_run_details[:,2]

    sigs_run_details=sigs_run_details[(hhs_run_details!=0) & (conv<1e-6)] #Removing H=0 case
    kks_run_details=kks_run_details[(hhs_run_details!=0) & (conv<1e-6)]
    hhs_run_details=hhs_run_details[(hhs_run_details!=0) & (conv<1e-6)]

    
    aas_convex=np.power(sig_ref_convex/sigs_run_details,2.0/3.0)
    rrs_convex=np.power(aas_convex,0.5)/(hhs_run_details)

    aas_concave=np.power(sig_ref_concave/sigs_run_details,2.0/3.0)
    rrs_concave=np.power(aas_concave,0.5)/(hhs_run_details)

    hh_chosen_convex=[]
    hh_chosen_concave=[]
    for j in range(0,3):
        difference_convex=np.absolute(rrs_convex-  chosen_rrs_convex[j])
        difference_concave=np.absolute(rrs_concave-  chosen_rrs_concave[j])
        ind_convex=np.argmin(difference_convex) 
        ind_concave=np.argmin(difference_concave)                       
        hh_chosen_convex.append(hhs_run_details[ind_convex])
        hh_chosen_concave.append(hhs_run_details[ind_concave])
        print("Unscaled H: " +str(hh_chosen_convex[j])+"  R/aN : " +str(rrs_convex[ind_convex]))
#        print("Unscaled H: " +str(hh_chosen_concave[j])+"  R/aN : " +str(rrs_concave[ind_concave]))


    files_prop = glob.glob(files_properties[i])
    files_deta = glob.glob(files_details[i])




    hhs = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[3]) for i in files_deta])
    kks = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[4]) for i in files_deta])


#    #Indices of chosen hhs
   
    hh_chosen_convex_values=[]
    hh_chosen_concave_values=[]
    files_prop_chosen_convex=[]
    files_prop_chosen_concave=[]
    files_details_chosen_convex=[]
    files_details_chosen_concave=[]
    for j in range(0,3):
        difference_convex=np.absolute(hhs-hh_chosen_convex[j])
        difference_concave=np.absolute(hhs-hh_chosen_concave[j])
        ind_convex=np.argmin(difference_convex) 
        ind_concave=np.argmin(difference_concave)
        hh_chosen_convex_values.append(hhs[ind_convex])
        hh_chosen_concave_values.append(hhs[ind_concave])
        files_prop_chosen_convex.append(files_prop[ind_convex])
        files_prop_chosen_concave.append(files_prop[ind_concave])
        files_details_chosen_convex.append(files_deta[ind_convex])
        files_details_chosen_concave.append(files_deta[ind_concave])

#        print(files_prop_chosen_convex[j])
    
        hh_convex=hh_chosen_convex_values[j]
        hh_concave=hh_chosen_concave_values[j]

        data_prop_convex=np.loadtxt(files_prop_chosen_convex[j],skiprows=1)
        data_details_convex=np.loadtxt(files_details_chosen_convex[j],skiprows=1)

        data_prop_concave=np.loadtxt(files_prop_chosen_concave[j],skiprows=1)
        data_details_concave=np.loadtxt(files_details_chosen_concave[j],skiprows=1)

        sig_convex=data_details_convex[0]
        sig_concave=data_details_concave[0]

        z_convex=data_prop_convex[:,2]
        z_concave=data_prop_concave[:,2]

        eps_convex=data_prop_convex[:,8]
        eps_concave=data_prop_concave[:,8]

        aa_convex=np.power(sig_ref_convex/sig_convex,2.0/3.0)
        rr_convex=np.power(aa_convex,0.5)/(hh_convex)
        
        aa_concave=np.power(sig_ref_concave/sig_concave,2.0/3.0)
        rr_concave=np.power(aa_concave,0.5)/(hh_concave)

        x_convex=z_convex*np.power(aa_convex,0.5)
        y_convex=eps_convex/sig_convex/np.power(aa_convex,0.5)

        x_concave=z_concave*np.power(aa_concave,0.5)
        y_concave=eps_concave/sig_concave/np.power(aa_concave,0.5)

        ax_convex=axes[2*i]
        ax_concave=axes[2*i+1]


        if(abs(rr_convex)>100): 
            lab_convex=r'$R / (a N_{a}) = \infty$' 
        else:
            lab_convex=r'$R / (a N_{a})$ = ' +str(round(rr_convex,1))

        if(abs(rr_concave)>100): 
            lab_concave=r'$R / (a N_{a}) = \infty$' 
        else:
            lab_concave=r'$R / (a N_{a})$ = ' +str(round(rr_concave,1))



        ax_convex.plot(x_convex,y_convex,label=lab_convex,linestyle='-',c=pl_cl[j])
        ax_concave.plot(x_concave,y_concave,label=lab_concave,linestyle='-',c=pl_cl[j])



#    for j in range(0,len(hh_chosen_convex)):
#        ind=hh_chosen_convex[j]
#        hh_temp=sorted_hhs[ind]
#        kk_temp=sorted_kks[ind]
#        prop_temp=sorted_files_prop[ind]
#        detail_temp=sorted_files_deta[ind]

#        data_prop=np.loadtxt(prop_temp,skiprows=1)
#        data_details=np.loadtxt(detail_temp,skiprows=1)

#        sig=data_details[0]

#        if hh_temp!=0:
#            aa=np.power(sig_ref/sig,2.0/3.0)
#            rr=np.power(aa,0.5)/(hh_temp)
#            if i==1:
#                print("Unscaled H: " +str(hh_temp)+" scaled R/aN : " +str(rr))


#    sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
#    geos, files,dws  = zip(*sorted_data)



#    data=[np.loadtxt(i,skiprows=1) for i in files]
#    sigs=[i[:,0] for i in data]
#    thickness=[i[:,1] for i in data]
#    eezs=[i[:,2] for i in data]
#    convs=[i[:,8] for i in data]
#    hhs=[i[:,13] for i in data]
#    kks=[i[:,14] for i in data]

ax11.set_xticks(np.arange(0,2.5,1.0))
ax12.set_xticks(np.arange(0,2.0,0.5))
ax13.set_xticks(np.arange(0,1.5,0.5))

ax21.set_xticks(np.arange(0,2.0,0.5))
ax22.set_xticks(np.arange(0,0.5,0.1))
ax23.set_xticks(np.arange(0,0.4,0.1))

ax11.set_yticks(np.arange(0,8,2))
ax12.set_yticks(np.arange(0,4,1))
ax13.set_yticks(np.arange(0,6,2))

ax21.set_yticks(np.arange(0,8,2))
ax22.set_yticks(np.arange(0,8,2))
ax23.set_yticks(np.arange(0,8,2))

ax11.legend(frameon=False,loc='center',bbox_to_anchor=(.55,0.8))
ax21.legend(frameon=False,loc='center',bbox_to_anchor=(.535,0.8))
ax11.set_xlim(0,2)
ax13.set_xlim(0,1)
ax11.set_ylim(0,6)
ax21.set_xlim(0,1.5)
ax22.set_xlim(0,0.4)
ax21.set_ylim(0,6)
ax12.set_xlim(0,1.5)
ax23.set_xlim(0,0.3)

######################
#### Printing plot ###
######################

plt.savefig("multi_plot_chend.pdf")
