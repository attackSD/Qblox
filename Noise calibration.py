from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline







#%%

def System_noise_avg_IQtimetrace(quantum_device:QuantumDevice,trace_recordlength:float,n_avg:int=1000,run:bool=True,q:str='q0',Save:bool=False):
    
    sche_func = Trace_sche 
    LO= f01[q]+IF
    hw_c= set_LO_frequency(quantum_device,q=q,type='xy',LO_frequency=LO)
    data = {}
    result = {}
    exp_kwargs= dict(trace_recordlength=trace_recordlength,
                     )
    def state_dep_sched(ini_state):
        sched_kwargs = dict(   
            q=q,
            ini_state=ini_state,
            pi_amp=pi_amp,
            pi_Du=pi_Du,
            R_amp=R_amp,
            R_duration=R_duration,
            R_integration=R_integration,
            R_inte_delay=R_inte_delay,
            trace_recordlength=trace_recordlength,
        )
        if run:
            if Save is True:
                write_presave_txt(Save_filepath+q+'_'+'System_noise_avg_IQtimetrace_')
                
            else: pass
        
            gettable = ScheduleGettable(
                quantum_device,
                schedule_function=sche_func, 
                schedule_kwargs=sched_kwargs,
                real_imag=True,
                batched=True,
            )
            quantum_device.cfg_sched_repetitions(n_avg)
            t_ds= gettable.get()
            
            data[ini_state] = t_ds
            
            show_args(exp_kwargs, title="System_noise_avg_IQtimetrace_kwargs: Meas.qubit="+q)
            show_args(Experi_info(q,globals()))
 
        else:
            pulse_preview(quantum_device,sche_func,sched_kwargs)
            
            show_args(exp_kwargs, title="System_noise_avg_IQtimetrace_kwargs: Meas.qubit="+q)
            show_args(Experi_info(q,globals()))
            
    data['trace_recordlength']= trace_recordlength   
    state_dep_sched('g')
    result[q]=  data  

    if Save is True:
        write_txt(Save_filepath+q+'_'+'System_noise_avg_IQtimetrace', "Avg_IQtimetrace_kwargs: Meas.qubit="+q,'\n\n',exp_kwargs,'\n\n',Experi_info(q,globals()),'\n\n','avg_times='+str(n_avg),'\n\n',hw_c)
        save_exper_info(Save_filepath+q+'_'+'System_noise_avg_IQtimetrace'+"Exp_parameters_save_",globals())
        save_data(Save_filepath+q+'_'+'System_noise_avg_IQtimetrace',locals(),'result')
    else: pass 
    return result


execute = True

if execute: 
    Avgtimetrace_result= System_noise_avg_IQtimetrace(quantum_device,
                                                      trace_recordlength=8*1e-6,
                                                      n_avg=20000,
                                                      run=True,
                                                      q='q4',
                                                      Save=True,)

#%%

plot_data =True
if plot_data:              
   for q in Avgtimetrace_result:   
       IF=6*1e9-R_F[q]
       BW=1.5*IF
       Avgtimetrace_plot(Avgtimetrace_result[q],IF,BW=BW)   
       para_info=dict(A_rf=R_amp[q],frf=R_F[q],kc=1.174*1e6,k=1.345*1e6,BW=BW)
       System_noise_analysis(Avgtimetrace_result[q],IF=IF,ti=5266*1e-9,para_info=para_info, 
                             Ac_info=Ac_info,n_avg=20000,
                             decay_window=[5204,7000],floor_window=[6800,7800])
   
       
       