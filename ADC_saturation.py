import sys
sys.path.append("/Users/LT/Desktop/Wei_en_program/Qblox")
from Pulse_schedule_library import *
from Save import load_data,load_exper_info
from support import *
#%matplotlib qt 
%matplotlib inline



#%%

def ADC_saturation(quantum_device:QuantumDevice,ro_p_min:float=0.01,ro_p_max:float=0.1,n_avg:int=1000,p_points:int=200,run:bool=True,q:str='q0',Save:bool=False):
    hw_c= quantum_device.hardware_config()
    sche_func = One_tone_fixed_F_sche
    data_save = {}
    ro_p_samples = linspace(ro_p_min,ro_p_max,p_points)
    ro_pulse_amp = ManualParameter(name="ro_amp", unit="", label="Readout pulse amplitude")
    ro_pulse_amp.batched = True
    spec_sched_kwargs = dict( 
        q=q,
        R_amp=ro_pulse_amp,
        R_duration=R_duration,
        R_integration=R_integration,
        R_inte_delay=R_inte_delay,
    )
    exp_kwargs= dict(Power=['start '+'%E' %ro_p_samples[0],'end '+'%E' %ro_p_samples[-1]],
                     p_points=p_points,)
    
    if run:
        if Save is True:
            write_presave_txt(Save_filepath+q+'_'+'ADC_saturation_')
            
        else: pass
    
        gettable = ScheduleGettable(
            quantum_device,
            schedule_function=sche_func, 
            schedule_kwargs=spec_sched_kwargs,
            real_imag=False,
            batched=True,
        )
        quantum_device.cfg_sched_repetitions(n_avg)
        meas_ctrl.gettables(gettable)
        meas_ctrl.settables(ro_pulse_amp)
        meas_ctrl.setpoints(ro_p_samples)
        
        
        
        p_ds = meas_ctrl.run("ADC_saturation")
        p_ds
        Amp,phase= dataset_to_array(dataset=p_ds,dims=1)
        data_save[q] = [ro_p_samples,Amp]
        
        show_args(exp_kwargs, title="ADC_saturation_kwargs: Meas.qubit="+q)
        show_args(Experi_info(q,globals()))
        
        if Save is True:
            write_txt(Save_filepath+q+'_'+'ADC_saturation', "ADC_saturation_kwargs: Meas.qubit="+q,'\n\n',exp_kwargs,'\n\n',Experi_info(q,globals()),'\n\n','avg_times='+str(n_avg),'\n\n',hw_c)
            save_exper_info(Save_filepath+q+'_'+'ADC_saturation_'+"Exp_parameters_save_",globals())
            save_data(Save_filepath+q+'_'+'ADC_saturation',locals(),'p_ds')
        else: pass
        
    else:
        sweep_para= np.array(ro_p_samples[:n_s])
        spec_sched_kwargs['R_amp']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(quantum_device,sche_func,spec_sched_kwargs)
        show_args(exp_kwargs, title="ADC_saturation: Meas.qubit="+q)
        show_args(Experi_info(q,globals()))
    return data_save


execute = True

if execute:
    data_bank_adc = ADC_saturation(quantum_device,
                                   ro_p_min=0.01,
                                   ro_p_max=0.2,
                                   n_avg=100,
                                   p_points=41,
                                   run=True,
                                   q='q0',
                                   Save=False,)

#%%
plot_data =True

if plot_data:
    for q in data_bank_adc:
        ADC_saturation_plot(q,data_bank_adc[q],ro_output_att=0,
                            fit_window_data_index=[0,11])




