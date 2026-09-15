#%%
from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline
#%%  Cavity_FluxDep_spec -------------------------------------------------------------------------------------------------------------------------

def Cavity_FluxDep_spec(ro_span_Hz:int=5e6,flux_min:float=0,flux_max:float=0.3,n_avg:int=1000,f_points:int=200,flux_points:int=200,run:bool=True,target_q:str='q0',meas_q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    hw_c= Exper_config.device.hardware_config()
    sche_func = One_tone_sche   
    ro_f_center = Exper_config.Readout_data.f_bare_guess[meas_q]
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,f_points)
    flux_samples = np.linspace(flux_min,flux_max,flux_points)
    freq = ManualParameter(name="frequency")
    Z_offset = flux_settable_map[target_q]
    spec_sched_kwargs = dict(frequencies=freq,
                              q=meas_q,
                              R_amp = Exper_config.Readout_data.R_amp,
                              Exper_config_input=Exper_config,
                              powerDep=False,
                              )
    if run:
        mission=dict(title="One-tone-fluxDep",
                meas_q=meas_q,
                quantum_device_input=Exper_config.device,
                meas_ctrl=meas_ctrl,
                sweep_degree=2,
                schedule_info=spec_sched_kwargs,
                schedule_func=sche_func,
                first_sweep=freq,
                second_sweep=Z_offset,
                first_samples=ro_f_samples,
                second_samples=flux_samples,
                single_shot=False,
                n_avg_or_shots=n_avg,
                real_imag=False,
                times=1,
                add_kwargs=dict(target_q=target_q,
                                meas_q=meas_q,
                                original_Z_sweep_samples=flux_samples),
                )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})         
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().S_21(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        if target_q==meas_q:
            initial_bias= Exper_config.Zq_data.Zq[meas_q]
            Update_Z_gate.Zq(Exper_config,meas_q,initial_bias)
        else:    
            flux_settable_map[target_q](0.00)
        Exper_config.get_All_info(meas_q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,meas_q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,meas_q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para= np.array(ro_f_samples[:n_s])
        spec_sched_kwargs['frequencies']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None

"""
Single readout pulse for the specific qubit "meas_q" + single dc-offset of Z voltage for the target qubit/coupler bias "target_q".
This measurement sets the default LO and f_bare_guess in "Exper_config" to be LO frequency and bare cavity frequency guess. 
Then, "first sweep" the IF frequency of IQ arbitrary waveform generator with ro_span_Hz.
I.e., "first sweep" the readout frequency range [f_bare_guess-ro_span_Hz , f_bare_guess+ro_span_Hz].
"Second sweep" the dc-offset of Z voltage.
I.e., range [flux_min , flux_max].
"""
#q0 -0.3~0.1 q1 -0.5~0.05
Raw_data_cfs, Process_data_cfs, id_cfs= Cavity_FluxDep_spec(ro_span_Hz = 2e6,
                                                            flux_min    = -1, # dc-offset min
                                                            flux_max    = 1, # dc-offset max
                                                            n_avg       = 100, #average times
                                                            f_points    = 101, # frequency points
                                                            flux_points = 41, # dc-offset points
                                                            run         = True,
                                                            target_q    = 'q0',  # bias target qubit
                                                            meas_q      = 'q0',  # readout target qubit
                                                            Save        = True,
                                                            Save_additional_args="PA_off") # additional argument on the beginning of file name

#%%   Plot data: Cavity_FluxDep_spec -------------------------------------------------------------------------------------------------------------------------
"""Cavity spectrum fitting (Smith chart).
To fit it correctly, you can give the target loaded quality factor (target_Ql) 
   or optionally "fix" the electrical delay to fit.  
"""
"""Flux dependence fitting (cosine dependence) for the results of cavity response fitting.
It will remove the incorrect "cavity spectrum fitting" results by Qi> 300000 or Qi< 100 or Qc> 50000 or Qc< 100 or np.abs(fr)>7 or fr<0.
The fitting window indexs correspond the correct results index, not original flux index.
If given fit_window_data_index is out of the index range of correct results, it will raise the error 'list index out of range'.

"""

Save_figure=True # Without save the data, you can't save the graph
plot_info=dict(data_type= 'Amplitude', # show the 2D map data for 'Amplitude' or 'Phase' 
               linecut=10,  # show the linecut fitting for the certain dc-offset 
               S21_normalize=True, # automatically normalize S21 
               color_bound=True, # 2D map data color bar bound
               bound_value=[0,1]) # 2D map data color bar bound value [lower bound value, upper bound value]
fit_info= dict(target_Ql=10000,electric_delay=None, # if electric_delay != None => electric_delay is fixed by given value when fitting
               Fitting_on=True, # Turn on flux dependence fitting
               fit_window_data_index= [[0, 11],[12,39]],)  
                #two fit_windows indicate [[start_index1,end_index1],[start_index2,end_index2]]
                
result_cfs= Analysis_engine().Cavity_FluxDep_spec(Raw_data_cfs,Process_data_cfs,fit_info)
sweet_Z,sweet_F = Visualize().Cavity_FluxDep_spec(Raw_data_cfs,Process_data_cfs,result_cfs,fit_info, plot_info,Save_figure,Save_graph_path,id_cfs) 

#%%  Update qubit bias point -------------------------------------------------------------------------------------------------------------------------
bias_at_sweet_spot=True # update both bias point and readout frequency at the resonant frequency of sweet spot

sweet_spot_choice_idx= 0 #choose the bias point (the bias information is listed in console)
q= Raw_data_cfs.meas_q         
 
if bias_at_sweet_spot:
    sweet_spot_offset= sweet_Z[sweet_spot_choice_idx]
    sweet_spot_R_F= sweet_F[sweet_spot_choice_idx]
    Update_Readout.R_F(Exper_config,q,sweet_spot_R_F*1e9)
    Update_Z_gate.Zq(Exper_config,q,sweet_spot_offset)  
# %%
