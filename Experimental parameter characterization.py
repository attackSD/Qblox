#%%
import matplotlib.pyplot as plt
import numpy as np
from tqdm import tqdm
from scipy import special
i=complex(0,1)
hbar = 1.054571800*1e-34
kB = 1.38e-23


#%% Rn
i=complex(0,1)
h = 2*np.pi*hbar
e = 1.602176634*1e-19
phi0 = 2.067e-15
kB = 1.38e-23
Z0=50
Tc = 1.23
Delta = 1.76*kB*Tc

#Qubit

phi = 0#np.linspace(-3e-15,3e-15,51)
Ejmax= 15*1E9
Ec= 194*1E6
Ej_Ec_ratio= Ejmax/Ec
Ej = Ejmax*np.cos(np.pi*phi/phi0)
Wa=(np.sqrt(8*Ejmax*Ec)-Ec)*2*np.pi
fa=Wa/(2*np.pi)
Rn= h*Delta/(8*e**2*Ejmax*h)




#%% Xeff, effective bare, X/keff ratio

def Readout(para):
    Ec= 2*np.pi*para['Ec']
    alpha= -Ec
    Wc= 2*np.pi*para['fc']
    Wa= 2*np.pi*para['fa']

    ke= 2*np.pi*para['ke']
    ki= 2*np.pi*para['ki']
    keff= ke+ki
    g= 2*np.pi*para['g']
    
    Delta_01= Wa-Wc
    Delta_12= Delta_01+alpha
    Xg= g**2/Delta_01
    Xe= 2*g**2/Delta_12- Xg
    
    X= Xg*alpha/((Delta_01+alpha))*Wc/Wa
    n_cri= Delta_01**2/(4*g**2)
    Ej= (Wa+Ec)**2/Ec/8
    print('Ej=',np.around(Ej/(2*np.pi),5),'GHz')
    print('Ej/Ec=',np.around(Ej/Ec,5))
    print('X_01=',-np.around(Xg*1e3/(2*np.pi),5),'MHz')
    print('X_eff=',-np.around(X*1e3/(2*np.pi),5),'MHz')
    print('fr_g=',np.around((Wc-Xg)/(2*np.pi),5),'GHz')
    print('fr_e=',np.around((Wc-Xe)/(2*np.pi),5),'GHz')
    print('fr_renorm=',np.around((2*Wc-Xg-Xe)/2/(2*np.pi),5),'GHz')
    print('X_eff/k_eff=',np.around(-X/keff,5))
    print('n_cri=',np.around(n_cri,5))
    print('1/k=',np.around(1/keff,5),'ns')
    print('')
    print('')
    
#para={'fa':4.8869,'fc':5.76139,'g':0.0492,'ke':0.0002908,'ki':0.000237,'Ec':0.302} #Mcdermott R1
#para={'fa':5.222943,'fc':6.21082,'g':0.055517,'ke':0.000359,'ki':0.000032,'Ec':0.294} #Mcdermott R2
#para={'fa':3.51844,'fc':6.39492,'g':0.04422,'ke':0.00013952,'ki':0.000200,'Ec':0.196} #T2Q
#para={'fa':4.576759,'fc':5.73838,'g':0.0639,'ke':0.000985,'ki':0.000167,'Ec':0.2} #5Q Q1
para={'fa':4.13078,'fc':5.9474,'g':0.0852,'ke':0.00159,'ki':0.000293,'Ec':0.207} #5Q Q2
Readout(para)


#%% Readout photon & power

def Readout(para):
    ke= 2*np.pi*para['ke']*1e9
    ki= 2*np.pi*para['ki']*1e9
    keff= ke+ki
    Wc= 2*np.pi*para['fc']*1e9
    Wrf= 2*np.pi*para['frf']*1e9
    delta= Wc-Wrf
    P_in= para['P_in']
    X= 2*np.pi*para['X_eff']*1e9
    amp= np.sqrt(para['IQ']**2*10**(P_in/10)/1000/hbar/Wrf)
    n_g= np.abs(amp*np.sqrt(ke/2)/(-i*(delta-X)-keff/2))**2
    n_e= np.abs(amp*np.sqrt(ke/2)/(-i*(delta+X)-keff/2))**2
    n_cri= para['n_cri']
    lam= np.sin((1/2)*np.arctan(np.sqrt((1+np.maximum(n_g,n_e))/n_cri)))**2
    
    print('n_g=',n_g)
    print('n_e=',n_e)
    print('lam=',lam)
    
para={'ki':0.0001,'ke':0.001,'fc':5,'frf':5, 'X_eff':0.001,'n_cri':50,'P_in':-135,'IQ':1}  
  
Readout(para)

#%% Xeff & photon number relation
n= np.linspace(0,10,201)
def X(n):
    return 1/np.sqrt(1+n)
    
fig, ax0 = plt.subplots(nrows =1,figsize =(6,8),dpi =250)  

ax0.plot(n,X(n)/X(0), color="b",label=r'$ Theory$', alpha=0.5, lw=2)  
ax0.set_xlabel(r"$n/n_{cri}$",size ='15')
ax0.tick_params('both',labelsize='8',labelbottom=True)
ax0.set_ylabel(r'$ \chi/\chi_{0}\ $',size ='15')
fig.tight_layout()

#%% effective temperature of qubit

def T(para):
    Pe= para['Pe']
    Wa= 2*np.pi*para['fa']*1e9
    Pg= 1-Pe
    T= (-hbar*Wa)/(kB*np.log(Pe/Pg))
    print('T=',np.around(T*1e3,3),'mK')
    
para={'Pe':0.0005799948,'fa':3.0852}
     
T(para)

def TtoPe(para):
    T=para['T']
    Wa= 2*np.pi*para['fa']*1e9
    Pe= 1/(1+np.exp(hbar*Wa/T/kB))
    print('Pe=',np.around(Pe*1e3,3))
    
para={'T':0.001,'fa':3.826 }

TtoPe(para)