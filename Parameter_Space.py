#%%
import copy
from Hardware_setting import*

def show_info(my_argument_dict: dict, title:str, q:str,all_info:bool):
    max_len_keys = max(set(map(len, my_argument_dict.keys())))
    width=40
    print('')
    print(("\033[1;32m"+title+"\033[0m").center(width))
    print("=" * 30)
    A = copy.deepcopy(my_argument_dict)
    for key_name, qubit_dict in A.items():
        for q_name, value in qubit_dict.items():
            if isinstance(value, (int, float, np.floating, np.integer)):
                A[key_name][q_name] = '%.4e' % (value)
            else:
                A[key_name][q_name] = str(value)     
    if q is not None:
        if all_info is True:
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
        else:
            pass
        print(
            "\n".join(
                [f"{k}= {v[q]}".expandtabs(max_len_keys + 1)
                    for k, v in  A.items()]
            )
        )
    return A




class Para_XY(): 
    def __init__(self,para_in):
        self.f01_guess = para_in['f01_guess']
        self.f01 = para_in['f01']
        self.f12 = para_in['f12']
        self.pi_2_01_amp = para_in['pi_2_01_amp']
        self.pi_01_amp = para_in['pi_01_amp']
        self.pi_01_Du = para_in['pi_01_Du']
        self.pi_12_amp = para_in['pi_12_amp']
        self.pi_12_Du = para_in['pi_12_Du']
        self.XY_Delay = para_in['XY_Delay']
        self.IF = para_in['IF']
        self.output_att = para_in['output_att']
        self.pulse_type = para_in['pulse_type']
        self.pulse_shape_info = para_in['pulse_shape_info']
        
class Para_R(): 
    def __init__(self,para_in):
        self.f_bare_guess = para_in['f_bare_guess']
        self.f_bare = para_in['f_bare']
        self.R_F = para_in['R_F']
        self.R_amp = para_in['R_amp']
        self.R_duration = para_in['R_duration']
        self.R_integration = para_in['R_integration']
        self.R_inte_delay = para_in['R_inte_delay']
        self.LO = para_in['LO']
        self.output_att = para_in['output_att']
        self.pulse_type = para_in['pulse_type']
        self.pulse_shape_info = para_in['pulse_shape_info']

class Para_Zq(): 
    def __init__(self,para_in):
        self.Zq = para_in['Zq']
        self.Zq_delay = para_in['Zq_delay']
        
class Para_Zc(): 
    def __init__(self,para_in):
        self.Zc = para_in['Zc']
        self.Zc_delay = para_in['Zc_delay']       
        
class Para_Acquisition(): 
    def __init__(self,para_in):
        self.IQ_g = para_in['IQ_g']
        self.IQ_e = para_in['IQ_e']
        self.IQ_f = para_in['IQ_f']
        self.IQ_d = para_in['IQ_d']
       
class Anal_XY(): 
    def __init__(self,anal_in):
        self.Standard_RB_1Q = anal_in['Standard_RB_1Q']
        self.Standard_RB_2Q = anal_in['Standard_RB_2Q']

class Anal_Zq(): 
    def __init__(self,anal_in):
        self.Cryoscope = anal_in['Cryoscope']
        self.Z_vs_f01_conversion = anal_in['Z_vs_f01_conversion']   

class Anal_R(): 
    def __init__(self,anal_in):
        self.f_eff_bare = anal_in['f_eff_bare']
        self.ac_Stark = anal_in['ac_Stark']

class Anal_Two_qubit_gate(): 
    def __init__(self,anal_in):
        self.iSWAP = anal_in['iSWAP']
        self.sqrt_iSWAP = anal_in['sqrt_iSWAP']
        self.CZ_pi = anal_in['CZ_pi']

class Anal_Charge_parity():
    def __init__(self,anal_in):
        self.f01_bar = anal_in['f01_bar']
        self.Max_delta_f01 = anal_in['Max_delta_f01']
        self.Charge_degeneracy_Vg = anal_in['Charge_degeneracy_Vg']

class Anal_Flux_crosstalk():
    def __init__(self,anal_in):
        self.matrix = anal_in['matrix']

def threshold_transformation(IQ_g, IQ_e):
    Ig,Qg,Ie,Qe= IQ_g[0],IQ_g[1],IQ_e[0],IQ_e[1]
    Cen_I,Cen_Q= (Ig+Ie)/2,(Qg+Qe)/2
    def thres_line(x,slope,b):
        return slope*x+b
    if Ig==Ie:
       theta= np.pi/2
       d= Cen_Q
       if Qe-Cen_Q>0:
           theta= theta+np.pi
       else:
           d= -d
    else:
        m= (Qe-Qg)/(Ie-Ig)
        m_thres= -1/(m)
        c= -m_thres*Cen_I+Cen_Q
        theta=  -np.arctan(-1/m_thres)+np.pi
        d=  -c*np.sin(theta)
        if (Qe- thres_line(Ie,m_thres,c)>0 and m_thres<0) or (Qe- thres_line(Ie,m_thres,c)<0 and m_thres>0):
            theta= theta+np.pi
            d= -d
        else:
            pass
    return (d, np.rad2deg(theta)%360)



class Experiment_parameters():
        """Experiment parameters initialization and configuration"""
        def __init__(self,para_input,quantum_device_input,flux_device,meas_device_input):
            self.para = copy.deepcopy(para_input)
            self.device= quantum_device_input
            self.flux= flux_device
            self.meas_device= meas_device_input
            self.q_list= meas_device_input['qubit']+meas_device_input['coupler']
            self.Readout= self.para['Readout']
            self.XY= self.para['XY_gate']
            self.Reset_time= self.para['Reset_time']
            self.Acquisition= self.para['Acquisition']
            self.Zq= self.para['Zq_gate']
            self.Zc= self.para['Zc_gate']
            self.Readout_data= Para_R(self.Readout)
            self.XY_data= Para_XY(self.XY)
            self.Zq_data= Para_Zq(self.Zq)
            self.Zc_data= Para_Zc(self.Zc)
            self.Acquisition_data= Para_Acquisition(self.Acquisition)

            for q in meas_device_input['qubit']:
                set_LO_frequency(self.device,q=q,type='ro',LO_frequency=self.Readout['LO'][q])
                set_attenuation(self.device,'xy',q, self.XY['output_att'][q])
                set_attenuation(self.device,'ro',q, self.Readout['output_att'][q])
                qubit= self.device.get_element(q)
                qubit.clock_freqs.f01(self.XY['f01'][q])
                qubit.clock_freqs.f12(self.XY['f12'][q])
                qubit.clock_freqs.readout(self.Readout['R_F'][q])
                qubit.reset.duration(self.Reset_time)
                acq_threshold,acq_rotation= threshold_transformation(self.Acquisition['IQ_g'][q],self.Acquisition['IQ_e'][q])
                qubit.measure.acq_threshold(acq_threshold)
                qubit.measure.acq_rotation(acq_rotation)
                self.flux[q](self.Zq['Zq'][q])
            if len(meas_device_input['coupler'])!=0:
                for qc in meas_device_input['coupler']:
                    self.flux[qc](self.Zc['Zc'][qc])
        def get_Reset(self):
            print('Reset time=',self.Reset_time)
        def get_Readout(self,q):
            show_info(self.Readout,title='Readout',q=q,all_info=True)
        def get_Acquisition(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('I_g=',self.Acquisition['IQ_g'][q][0],'Q_g=',self.Acquisition['IQ_g'][q][1])
            print('I_e=',self.Acquisition['IQ_e'][q][0],'Q_e=',self.Acquisition['IQ_e'][q][1])
            print('I_f=',self.Acquisition['IQ_f'][q][0],'Q_f=',self.Acquisition['IQ_f'][q][1])
            print('I_d=',self.Acquisition['IQ_d'][q][0],'Q_d=',self.Acquisition['IQ_d'][q][1])
        def get_XY_gate(self,q):
            show_info(self.XY,title='XY_gate',q=q,all_info=True)
        def get_Zq_gate(self,q):
            """Qubit Z bias offset,q=q0,q1..."""
            show_info(self.Zq,title='Zq_gate',q=q,all_info=True)
        def get_Zc_gate(self,qc):
            """Coupler Z bias offset,qc=qc0,qc1..."""
            show_info(self.Zc,title='Zc_gate',q=qc,all_info=True)
        def get_All_Z_gate(self):
            print(self.Zq)
            print(self.Zc)
        def get_All_info(self,q):
            print("")
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print("=" * 30) 
            print('Reset time=',self.Reset_time)
            show_info(self.XY,title='XY_gate',q=q,all_info=False)
            show_info(self.Readout,title='Readout',q=q,all_info=False)
            width=40
            print("")
            print(("\033[1;32m"+'Zq_gate'+"\033[0m").center(width))
            print("=" * 30)    
            for q_ in self.meas_device['qubit']:
                print(q_+" Zq",self.Zq['Zq'][q_]," Zq_delay",self.Zq['Zq_delay'][q_])
            print("")
            print(("\033[1;32m"+'Zc_gate'+"\033[0m").center(width))
            print("=" * 30)
            for qc in self.meas_device['coupler']:
                print(qc+" Zc",self.Zc['Zc'][qc]," Zc_delay",self.Zc['Zc_delay'][qc])
            print("")    
            print(("\033[1;32m"+'Acquisition'+"\033[0m").center(width))
            print("=" * 30)    
            print('I_g=',self.Acquisition['IQ_g'][q][0],'Q_g=',self.Acquisition['IQ_g'][q][1])
            print('I_e=',self.Acquisition['IQ_e'][q][0],'Q_e=',self.Acquisition['IQ_e'][q][1])
            print('I_f=',self.Acquisition['IQ_f'][q][0],'Q_f=',self.Acquisition['IQ_f'][q][1])
            print('I_d=',self.Acquisition['IQ_d'][q][0],'Q_d=',self.Acquisition['IQ_d'][q][1])

class Update_Readout(Experiment_parameters):
        """Update Readout information here"""
        def __init__(self): 
            super().__init__()
        def f_bare_guess(self,q,value):
            """value= bare cavity frequency guess, unit: Hertz"""
            self.Readout['f_bare_guess'][q] = value  
            self.get_Readout(q)
        def f_bare(self,q,value):
            """value= bare cavity frequency, unit: Hertz"""
            self.Readout['f_bare'][q] = value    
            self.get_Readout(q)
        def R_F(self,q,value):
            """value= readout frequency, unit: Hertz"""
            self.Readout['R_F'][q] = value    
            qubit= self.device.get_element(q)
            qubit.clock_freqs.readout(value)
            self.get_Readout(q)
        def R_amp(self,q,value):
            """value= readout amplitude, unit: dimensionless"""
            self.Readout['R_amp'][q] = value 
            self.get_Readout(q)
        def R_duration(self,q,value):
            """value= readout duration, unit: second"""
            self.Readout['R_duration'][q] = value    
            self.get_Readout(q)
        def R_integration(self,q,value):
            """value= readout integration time, unit: second"""
            self.Readout['R_integration'][q] = value    
            self.get_Readout(q)
        def R_inte_delay(self,q,value):
            """value= readout integration start time delay, unit: second"""
            self.Readout['R_inte_delay'][q] = value    
            self.get_Readout(q)
        def LO(self,q,value):
            """value= readout LO frequency, unit: Hertz"""
            self.Readout['LO'][q] = value   
            hw_c=set_LO_frequency(self.device,q=q,type='ro',LO_frequency=value)
            self.get_Readout(q)  
            return hw_c
        def output_att(self,q,value):
            """value= readout output attenuation, unit: dB,
               limitation: 0~60 dB in 2dB steps"""
            self.Readout['output_att'][q] = value  
            set_attenuation(self.device,'ro',q, value)
            self.get_Readout(q) 
        def R_pulse_time(self,q,value):
            """Update both readout duration/integration
                value= readout duration/integration, unit: second"""
            self.Readout['R_duration'][q] = value
            self.Readout['R_integration'][q] = value    
            self.get_Readout(q)
        def pulse_type(self,q,value):
            """Update readout pulse type choice: Smooth_Square, DRACHMA, Gaussian, Square"""
            self.Readout['pulse_type'][q] = value  
            self.get_Readout(q)
        def pulse_shape_info(self,q,value):
            """Update readout pulse shape info: 
            e.g., DRACHMA needs dict(kl=??,X_eff=??)"""
            self.Readout['pulse_shape_info'][q] = value  
            self.get_Readout(q)

           
class Update_XY_gate(Experiment_parameters):
        """Update XY_gate information here. 
           Note that pi/2 and pi pulse share the same pi duration""" 
        def __init__(self): 
            super().__init__()
        def f01_guess(self,q,value):
            """value= qubit 01 transition frequency guess, unit: Hertz"""
            self.XY['f01_guess'][q] = value    
            self.get_XY_gate(q)
        def f01(self,q,value):
            """value= characterized qubit 01 transition frequency, unit: Hertz"""
            self.XY['f01'][q] = value  
            qubit= self.device.get_element(q)
            qubit.clock_freqs.f01(value)
            self.get_XY_gate(q)
        def f12(self,q,value):
            """value= characterized qubit 12 transition frequency, unit: Hertz"""
            self.XY['f12'][q] = value
            qubit= self.device.get_element(q)
            qubit.clock_freqs.f12(value)    
            self.get_XY_gate(q)
        def pi_2_01_amp(self,q,value):
            """value= pi/2 pulse for 01 transition amplitude, unit: dimensionless"""
            self.XY['pi_2_01_amp'][q] = value    
            self.get_XY_gate(q)
        def pi_01_amp(self,q,value):
            """value= pi pulse for 01 transition amplitude, unit: dimensionless"""
            self.XY['pi_01_amp'][q] = value    
            self.get_XY_gate(q)
        def pi_01_Du(self,q,value):
            """value= pi pulse duration for 01 transition, unit: second"""
            self.XY['pi_01_Du'][q] = value    
            self.get_XY_gate(q)
        def pi_12_amp(self,q,value):
            """value= pi pulse for 12 transition amplitude, unit: dimensionless"""
            self.XY['pi_12_amp'][q] = value    
            self.get_XY_gate(q)
        def pi_12_Du(self,q,value):
            """value= pi pulse duration for 12 transition, unit: second"""
            self.XY['pi_12_Du'][q] = value    
            self.get_XY_gate(q)
        def XY_Delay(self,q,value):
            """Qubit XY gate delay"""
            self.XY['XY_Delay'][q] = value    
            self.get_XY_gate(q)    
        def IF(self,q,value):
            """value= heterodyne up-conversion intermediate frequency of XY gate, unit: Hertz"""
            self.XY['IF'][q] = value    
            self.get_XY_gate(q)   
        def output_att(self,q,value):
            """value= XY output attenuation, unit: dB,
               limitation: 0~30 dB in 2dB steps"""
            self.XY['output_att'][q] = value    
            set_attenuation(self.device,'xy',q, value)
            self.get_XY_gate(q)  
        def pulse_type(self,q,value):
            """Update XY pulse type choice: DRAG, Gaussian"""
            self.XY['pulse_type'][q] = value  
            self.get_XY_gate(q)
        def pulse_shape_info(self,q,value):
            """Update XY pulse shape info: 
            e.g., DRAG needs dict(alpha=??,Delta=??)"""
            self.XY['pulse_shape_info'][q] = value  
            self.get_XY_gate(q)
                
class Update_Z_gate(Experiment_parameters):
        def __init__(self): 
            super().__init__()
        def Zq(self,q,value):
            """value= Qubit Z bias offset,q=q0,q1..., unit: dimensionless"""
            self.Zq['Zq'][q] = value    
            #self.flux[q](value/np.sqrt(2))
            self.flux[q](value)
            self.get_Zq_gate(q)
        def Zc(self,qc,value):
            """value= coupler Z bias offset,qc=qc0,qc1..., unit: dimensionless"""
            self.Zc['Zc'][qc] = value 
            #self.flux[qc](value/np.sqrt(2))
            self.flux[qc](value)
            self.get_Zc_gate(qc)
        def Zq_delay(self,q,value):
            """value= qubit Z gate delay,q=q0,q1..., unit: second"""
            self.Zq['Zq_delay'][q] = value    
            self.get_Zq_gate(q)
        def Zc_delay(self,qc,value):
            """value= coupler Z gate delay,qc=qc0,qc1..., unit: second"""
            self.Zc['Zc_delay'][qc] = value    
            self.get_Zc_gate(qc)

            
class Update_Reset_time(Experiment_parameters):
        def __init__(self): 
            super().__init__()
        def Reset(self,value):
            """value= reset time for two readout pulses, unit: second"""
            self.Reset_time= value  
            self.para['Reset_time']=value
            for q in self.meas_device['qubit']:
                qubit= self.device.get_element(q)
                qubit.reset.duration(value)
            self.get_Reset() 
            
class Update_Acquisition(Experiment_parameters):
        def __init__(self): 
            super().__init__()
        def g_state(self,q,value):
            """value=[Ig,Qg], unit: volt"""
            self.Acquisition['IQ_g'][q][0]= value[0] 
            self.Acquisition['IQ_g'][q][1]= value[1]
            qubit= self.device.get_element(q)
            acq_threshold,acq_rotation= threshold_transformation(self.Acquisition['IQ_g'][q],self.Acquisition['IQ_e'][q])
            qubit.measure.acq_threshold(acq_threshold)
            qubit.measure.acq_rotation(acq_rotation) 
            print('d=',acq_threshold,'theta=',acq_rotation)
            self.get_Acquisition(q)  
        def e_state(self,q,value):
            """value=[Ie,Qe], unit: volt"""
            self.Acquisition['IQ_e'][q][0]= value[0] 
            self.Acquisition['IQ_e'][q][1]= value[1]
            qubit= self.device.get_element(q)
            acq_threshold,acq_rotation= threshold_transformation(self.Acquisition['IQ_g'][q],self.Acquisition['IQ_e'][q])
            qubit.measure.acq_threshold(acq_threshold)
            qubit.measure.acq_rotation(acq_rotation)  
            print('d=',acq_threshold,'theta=',acq_rotation)
            self.get_Acquisition(q)
        def f_state(self,q,value):
            """value=[If,Qf], unit: volt"""
            self.Acquisition['IQ_f'][q][0]= value[0] 
            self.Acquisition['IQ_f'][q][1]= value[1]   
            self.get_Acquisition(q) 
        def d_state(self,q,value):
            """value=[Id,Qd], unit: volt"""
            self.Acquisition['IQ_d'][q][0]= value[0] 
            self.Acquisition['IQ_d'][q][1]= value[1]   
            self.get_Acquisition(q) 
            
         
            
         
            
         
class Analysis_parameters():
        """Parameters save from different analyses"""
        def __init__(self,anal_input,meas_device_input):
            with suppress(ValueError, KeyError):
                self.para = copy.deepcopy(anal_input)
                self.XY_gate= self.para['XY_gate']
                self.Zq_gate= self.para['Zq_gate']
                self.Readout= self.para['Readout']
                self.Two_qubit_gate= self.para['Two_qubit_gate']
                self.Charge_parity= self.para['Charge_parity']
                self.Flux_crosstalk= self.para['Flux_crosstalk']
                self.meas_device= meas_device_input
                self.q_list= meas_device_input['qubit']+meas_device_input['coupler']
                self.XY_gate_data= Anal_XY(self.XY_gate)
                self.Zq_gate_data= Anal_Zq(self.Zq_gate)
                self.Readout_data= Anal_R(self.Readout)
                self.Two_qubit_gate_data= Anal_Two_qubit_gate(self.Two_qubit_gate)
                self.Charge_parity_data= Anal_Charge_parity(self.Charge_parity)
                self.Flux_crosstalk_data= Anal_Flux_crosstalk(self.Flux_crosstalk)

        def get_Standard_RB_1Q(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Standard_RB_1Q_info\n',self.XY_gate['Standard_RB_1Q'][q]) 
            return self.XY_gate['Standard_RB_1Q'][q]
        def get_Standard_RB_2Q(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Standard_RB_2Q_info\n',self.XY_gate['Standard_RB_2Q'][q])
            return self.XY_gate['Standard_RB_2Q'][q]
        def get_Cryoscope(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Cryoscope_info\n',self.Zq_gate['Cryoscope'][q])    
            return self.Zq_gate['Cryoscope'][q]
        def get_Z_vs_f01_conversion(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Z_vs_f01_conversion_info\n',self.Zq_gate['Z_vs_f01_conversion'][q]) 
            return self.Zq_gate['Z_vs_f01_conversion'][q]
        def get_f_eff_bare(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('f_eff_bare_info\n',self.Readout['f_eff_bare'][q])   
            return self.Readout['f_eff_bare'][q]
        def get_ac_Stark(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('ac_Stark_info\n',self.Readout['ac_Stark'][q]) 
            return self.Readout['ac_Stark'][q]
        def get_iSWAP(self,qiqj): 
            """qiqj= q0q1,q1q2,q2q3,q3q4"""
            print("\033[1;34mTarget qubit=\033[0m","\033[1;32m"+qiqj+"\033[0m")
            print('iSWAP_info\n',self.Two_qubit_gate['iSWAP'][qiqj])   
            return self.Two_qubit_gate['iSWAP'][qiqj]
        def get_sqrt_iSWAP(self,qiqj):
            """qiqj= q0q1,q1q2,q2q3,q3q4"""
            print("\033[1;34mTarget qubit=\033[0m","\033[1;32m"+qiqj+"\033[0m")
            print('sqrt_iSWAP_info\n',self.Two_qubit_gate['sqrt_iSWAP'][qiqj])  
            return self.Two_qubit_gate['sqrt_iSWAP'][qiqj]
        def get_CZ_pi(self,qiqj): 
            """qiqj= q0q1,q1q2,q2q3,q3q4"""
            print("\033[1;34mTarget qubit=\033[0m","\033[1;32m"+qiqj+"\033[0m")
            print('CZ_pi_info\n',self.Two_qubit_gate['CZ_pi'][qiqj])  
            return self.Two_qubit_gate['CZ_pi'][qiqj]
        def get_f01_bar(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('f01_bar_info\n',self.Charge_parity['f01_bar'][q]) 
            return self.Charge_parity['f01_bar'][q]
        def get_Max_delta_f01(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Max_delta_f01_info\n',self.Charge_parity['Max_delta_f01'][q]) 
            return self.Charge_parity['Max_delta_f01'][q]
        def get_Charge_degeneracy_Vg(self,q):
            print("\033[1;34mQubit=\033[0m","\033[1;32m"+q+"\033[0m")
            print('Charge_degeneracy_Vg_info\n',self.Charge_parity['Charge_degeneracy_Vg'][q]) 
            return self.Charge_parity['Charge_degeneracy_Vg'][q]
        def get_Flux_crosstalk_matrix(self):
            flux_array= pd.DataFrame(np.around(self.Flux_crosstalk['matrix'],3), index=self.q_list, columns=self.q_list)
            flux_array.columns = pd.MultiIndex.from_product(
                [['Source_q'], flux_array.columns],)
            flux_array.index = pd.MultiIndex.from_product(
                [['Detect_q'], flux_array.index],)
            print('Flux_crosstalk_info\n') 
            print(flux_array)
      
           
class Update_XY_gate_analysis(Analysis_parameters):
        """Update XY gate analysis information here"""
        def __init__(self): 
            super().__init__()
        def Standard_RB_1Q(self,q,value):
            """value= standard_RB_1Q analysis pack"""
            self.XY_gate['Standard_RB_1Q'][q] = value  
            self.get_Standard_RB_1Q(q)
        def Standard_RB_2Q(self,q,value):
            """value= standard_RB_2Q analysis pack"""
            self.XY_gate['Standard_RB_2Q'][q] = value 
            self.get_Standard_RB_2Q(q)

class Update_Z_gate_analysis(Analysis_parameters):
        """Update Z gate analysis information here"""
        def __init__(self): 
            super().__init__()
        def Cryoscope(self,q,value):
            """value= Cryoscope analysis pack"""
            self.Zq_gate['Cryoscope'][q] = value 
            self.get_Cryoscope(q)
        def Z_vs_f01_conversion(self,q,value):
            """value= Z versus f01_conversion analysis pack"""
            self.Zq_gate['Z_vs_f01_conversion'][q] = value  
            self.get_Z_vs_f01_conversion(q)

            
class Update_Readout_analysis(Analysis_parameters):
        """Update Z gate analysis information here"""
        def __init__(self): 
            super().__init__()
        def f_eff_bare(self,q,value):
            """value= f_eff_bare analysis pack"""
            self.Readout['f_eff_bare'][q] = value 
            self.get_f_eff_bare(q)
        def ac_Stark(self,q,value):
            """value= ac_Stark analysis pack"""
            self.Readout['ac_Stark'][q] = value
            self.get_ac_Stark(q)
            
class Update_Two_qubit_gate_analysis(Analysis_parameters):
        """Update Two_qubit_gate analysis information here"""
        def __init__(self): 
            super().__init__()
        def iSWAP(self,qiqj,value):
            """value= iSWAP analysis pack, qiqj= q0q1,q1q2,q2q3,q3q4"""
            self.Two_qubit_gate['iSWAP'][qiqj] = value 
            self.get_iSWAP(qiqj)
        def sqrt_iSWAP(self,qiqj,value):
            """value= sqrt_iSWAP analysis pack, qiqj= q0q1,q1q2,q2q3,q3q4"""
            self.Two_qubit_gate['sqrt_iSWAP'][qiqj] = value 
            self.get_sqrt_iSWAP(qiqj)
        def CZ_pi(self,qiqj,value):
            """value= CZ_pi analysis pack, qiqj= q0q1,q1q2,q2q3,q3q4"""
            self.Two_qubit_gate['CZ_pi'][qiqj] = value 
            self.get_CZ_pi(qiqj)

class Update_Charge_parity_analysis(Analysis_parameters):
        """Update Charge parity analysis information here"""
        def __init__(self): 
            super().__init__()
        def f01_bar(self,q,value):
            """value= f01_bar analysis pack"""
            self.Charge_parity['f01_bar'][q] = value 
            self.get_f01_bar(q)
        def Max_delta_f01(self,q,value):
            """value= Max_delta_f01 analysis pack"""
            self.Charge_parity['Max_delta_f01'][q] = value 
            self.get_Max_delta_f01(q)
        def Charge_degeneracy_Vg(self,q,value):
            """value= Charge_degeneracy_Vg analysis pack"""
            self.Charge_parity['Charge_degeneracy_Vg'][q] = value 
            self.get_Charge_degeneracy_Vg(q)

class Update_Flux_crosstalk_analysis(Analysis_parameters):
        """Update Flux_crosstalk analysis information here"""
        def __init__(self): 
            super().__init__()
        def matrix(self,source_q,detect_q, value):
            """value= slope= Z(detect_q)/Z(source_q)"""
            flux_array= self.Flux_crosstalk['matrix']
            flux_array[source_q][detect_q]= value
            self.Flux_crosstalk['matrix'] =  flux_array
            self.get_Flux_crosstalk_matrix()



# %%
