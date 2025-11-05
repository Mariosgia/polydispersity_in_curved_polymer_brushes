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

def exp_fit(x, a,b,c ):
    y = b+c*np.exp(-x/a)
    return y


#Plotting parameters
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
plt.rc('legend', fontsize=7.,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'


##### Adding plots
gs1=GridSpec(1,1, left=.13, bottom=0.17, right=.975, top=.98)


ax11 = plt.subplot(gs1[0,0])
#ax12 = plt.subplot(gs1[0,1])
#ax13 = plt.subplot(gs1[0,2])

#ax21 = plt.subplot(gs1[1,0])
#ax22 = plt.subplot(gs1[1,1])
#ax23 = plt.subplot(gs1[1,2])

#axes=[ax11,ax21,ax12,ax22,ax13,ax23]




ax11.set_ylabel("Overlap")
#ax21.set_ylabel(r"$\epsilon(z)(h)/\sigma$")

ax11.set_xlabel(r"$H(aN_{a}) (\sigma w /a)^{1/3}$")
#ax22.set_xlabel(r"$z / (aN_{a})$")
#ax23.set_xlabel(r"$z / (aN_{a})$")



#Importing data
files_dw_20_properties= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/properties.dat' 
files_dw_12_properties= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/properties.dat'
files_dw_102_properties= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/properties.dat'

files_dw_20_details= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/details.dat'
files_dw_12_details= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/details.dat'
files_dw_102_details= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/details.dat'

files_properties_nam=[files_dw_20_properties,files_dw_12_properties,files_dw_102_properties]
files_details_nam=[files_dw_20_details,files_dw_12_details,files_dw_102_details]

run_details_dw_20="../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/runs_details.dat"
run_details_dw_12="../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/runs_details.dat"
run_details_dw_102="../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/runs_details.dat"

run_details_names=[run_details_dw_20,run_details_dw_12,run_details_dw_102]


prop_dw_20_reference='../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_0.00000_K_0.0000000000/properties.dat' 
prop_dw_12_reference='../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_0.00000_K_0.0000000000/properties.dat' 
prop_dw_102_reference='../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_0.00000_K_0.0000000000/properties.dat' 

det_dw_20_reference='../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_0.00000_K_0.0000000000/details.dat' 
det_dw_12_reference='../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_0.00000_K_0.0000000000/details.dat' 
det_dw_102_reference='../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_0.00000_K_0.0000000000/details.dat' 

files_prop_ref=[prop_dw_20_reference,prop_dw_12_reference,prop_dw_102_reference]
files_det_ref=[det_dw_20_reference,det_dw_12_reference,det_dw_102_reference]

dws=[2.0,1.2,1.02]
pl_cl=[(1, 0.659, 0,0.7),(0.004, 0.522, 0.039,0.7),(0, 0, 1,0.7)]
      
xx_inter=np.linspace(0.00001,1,10000)


#for i in range(0,len(files_details_nam)):
for i in range(0,3):
    nam_prop_ref=files_prop_ref[i]
    nam_det_ref=files_det_ref[i]

    prop_ref=np.loadtxt(nam_prop_ref,skiprows=0)
    det_ref=np.loadtxt(nam_det_ref,skiprows=0)

    xxref=prop_ref[:,2]/det_ref[1]
    yyref=prop_ref[:,8]*det_ref[1]/det_ref[0]

    yyref_inter=np.interp(xx_inter, xxref, yyref)

    nam_prop=files_properties_nam[i]
    nam_det=files_details_nam[i]


    files_prop = glob.glob(nam_prop)
    files_details = glob.glob(nam_det)
        


    hhsig=[]
    overlap=[]
    for k in range(0,len(files_prop)):
        
        hh= float(re.findall(r"[-+]?(?:\d*\.*\d+)",files_prop[k])[3])
        if (hh < 0 ):
            continue
       
#        print(files_prop[k])
#        print(files_details[k])

        prop=np.loadtxt(files_prop[k],skiprows=0)
        det=np.loadtxt(files_details[k],skiprows=0)
        

        
        sig=det[0]
        h=det[1]
        conv=det[8]
        eez=det[2]

        if (hh < 0 and eez!=0 ):
            continue 

        if conv > 1e-6:
            continue        
        
        chend=prop[:,8]
        z=prop[:,2]

        xx=z/h
        yy=chend*h/sig

        yy_inter = np.interp(xx_inter, xx, yy)
    
#        xx_inter=xx_inter[(yy_inter!=0)]
#        yyref_inter=yyref_inter[(yy_inter!=0)]
#        yy_inter=yy_inter[(yy_inter!=0)]

        yy_overlap=np.minimum(yy_inter, yyref_inter)
        
        overlap_value=np.trapz(yy_overlap,xx_inter)
    
#        if (hh == 0):
#            norm=overlap_value

#        if (np.power(sig,1.0/3.0)*hh >5.4 and np.power(sig,1.0/3.0)*hh<5.6):
#            print(files_prop[k])
#            print(np.power(sig,1.0/3.0)*hh )
#            ax11.scatter(xx_inter,yyref_inter)
#        overlap_value=np.trapz(yyref_inter*np.log(yyref_inter/yy_inter),xx_inter)
    
        hhsig.append(np.power(sig,1.0/3.0)*hh)
        overlap.append(overlap_value)
        


    lab=r'$ N_{w}/N_{a}= $ ' + str(dws[i])
    norm=1
    sorted_indices = np.argsort(hhsig)
    hhsig=np.array(hhsig)[sorted_indices]
    overlap=np.array(overlap)[sorted_indices]/norm
#    popt, pcov = curve_fit(exp_fit, hhsig, overlap)
#    print(popt)
 #   a=popt[0]
  #  b=popt[1]
   # c=popt[2]
    ax11.plot(hhsig,overlap,c=pl_cl[i], label=lab)
    #ax11.plot(hhsig,exp_fit(hhsig,a,b,c))



#ax11.set_xticks(np.arange(0,2.5,1.0))
#ax12.set_xticks(np.arange(0,2.0,0.5))
#ax13.set_xticks(np.arange(0,1.5,0.5))

#ax21.set_xticks(np.arange(0,2.0,0.5))
#ax22.set_xticks(np.arange(0,0.5,0.1))
#ax23.set_xticks(np.arange(0,0.4,0.1))

#ax11.set_yticks(np.arange(0,8,2))
#ax12.set_yticks(np.arange(0,4,1))
#ax13.set_yticks(np.arange(0,6,2))

#ax21.set_yticks(np.arange(0,8,2))
#ax22.set_yticks(np.arange(0,8,2))
#ax23.set_yticks(np.arange(0,8,2))

ax11.legend(frameon=False,loc='center',bbox_to_anchor=(.83,0.87))
#ax21.legend(frameon=False,loc='center',bbox_to_anchor=(.535,0.8))
ax11.set_xlim(0,30)
#ax13.set_xlim(0,1)
#ax11.set_ylim(0,6)
#ax21.set_xlim(0,1.5)
#ax22.set_xlim(0,0.4)
#ax21.set_ylim(0,6)
#ax12.set_xlim(0,1.5)
#ax23.set_xlim(0,0.3)

######################
#### Printing plot ###
######################
#plt.show()
plt.savefig("overlap.pdf")
