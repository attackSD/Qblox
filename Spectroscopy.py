

from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%% Large_range_spec -------------------------------------------------------------------------------------------------------------------------


def Large_range_spec(given_LO:float,ro_span_Hz:int=5e6,n_avg:int=1000,points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    ro_f_center = given_LO
    back_LO= Exper_config.Readout_data.LO[q]
    hw_c= Update_Readout.LO(Exper_config,q,given_LO) 
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,points)
    freq = ManualParameter(name="frequency")
    sche_func=One_tone_sche
    spec_sched_kwargs = dict(frequencies=freq,
                                q = q,
                                R_amp = Exper_config.Readout_data.R_amp,
                                Exper_config_input=Exper_config,
                                powerDep=False,
                            )
    mission=dict(title="Large_range_spec",
                 meas_q=q,
                 quantum_device_input=Exper_config.device,
                 meas_ctrl=meas_ctrl,
                 sweep_degree=1,
                 schedule_info=spec_sched_kwargs,
                 schedule_func=sche_func,
                 first_sweep=freq,
                 second_sweep=None,
                 first_samples=ro_f_samples,
                 second_samples=None,
                 single_shot=False,
                 n_avg_or_shots=n_avg,
                 real_imag=False,
                 times=1,
                 add_kwargs=dict(given_LO=given_LO),
                 )
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().S_21(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        # move LO back to original setting
        hw_c= Update_Readout.LO(Exper_config,q,back_LO) 
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para= np.array(ro_f_samples[:n_s])
        spec_sched_kwargs['frequencies']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None




"""
One readout pulse for the specific qubit "q".
This measurement sets the "given_LO" to be LO frequency.
Then, sweep the IF frequency of IQ arbitrary waveform generator with ro_span_Hz.
I.e., sweep the readout frequency range [given_LO-ro_span_Hz , given_LO+ro_span_Hz].
"""


Raw_data_lrs, Process_data_lrs, id_lrs= Large_range_spec(given_LO   = 6*1e9,
                                                        ro_span_Hz = 200e6, # IF frequency span (maximum 500*1e6)
                                                        n_avg  = 100, #average times
                                                        points = 501, # sweep points(the maximum is 801 because of the memory size)
                                                        run    = True, # If false, it shows the pulse diagram example in Plotly
                                                        q      = 'q0', #choose the readout condition for the specific qubit 
                                                        Save   = False, #save data
                                                        Save_additional_args="PA_off") # additional argument on the beginning of file name

#%% Plot data: Large_range_spec -------------------------------------------------------------------------------------------------------------------------
  
Save_figure=True # Without save the data, you can't save the graph
result_lrs= Analysis_engine().Dummy(Raw_data_lrs,Process_data_lrs)
Visualize().Large_range_spec(result_lrs,Save_figure,Save_graph_path,id_lrs) 


#%%  Cavity_spec -------------------------------------------------------------------------------------------------------------------------
def Cavity_spec(ro_span_Hz:int=5e6,n_avg:int=1000,points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    hw_c= Exper_config.device.hardware_config()
    sche_func = One_tone_sche
    ro_f_center = Exper_config.Readout_data.f_bare_guess[q]
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,points)
    freq = ManualParameter(name="frequency")
    spec_sched_kwargs= dict(frequencies=freq,
                            q=q, 
                            R_amp = Exper_config.Readout_data.R_amp,
                            Exper_config_input=Exper_config,
                            powerDep=False,
                            )
    if run:
        mission=dict(title="Cavity_spec",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=None,
                        first_samples=ro_f_samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=False,
                        times=1,
                        add_kwargs={},
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().S_21(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para= np.array(ro_f_samples[:n_s])
        spec_sched_kwargs['frequencies']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None

"""
Single readout pulse for the specific qubit "q".
This measurement sets the default LO and f_bare_guess in "Exper_config" to be LO frequency and bare cavity frequency guess. 
Then, sweep the IF frequency of IQ arbitrary waveform generator with ro_span_Hz.
I.e., sweep the readout frequency range [f_bare_guess-ro_span_Hz , f_bare_guess+ro_span_Hz].
"""
Raw_data_cs,Processed_data_cs, id_cs= Cavity_spec(ro_span_Hz = 3e6, # IF frequency span
                                                    n_avg  = 300, #average times
                                                    points = 101, # sweep points(the maximum is 801 because of the memory size)
                                                    run    = True, # If false, it shows the pulse diagram example in Plotly
                                                    q      = 'q4', #choose the readout condition for the specific qubit
                                                    Save   = False, #save data
                                                    Save_additional_args="PA_off") # additional argument on the beginning of file name


#%% Plot data: Cavity_spec -------------------------------------------------------------------------------------------------------------------------
"""Cavity spectrum fitting (Smith chart).
To fit it correctly, you can give the target loaded quality factor (target_Ql) 
or optionally "fix" the electrical delay to fit.
"""
Save_figure=True # Without save the data, you can't save the graph
fit_info=dict(target_Ql=10000,electric_delay=2e-8,) # if electric_delay != None => electric_delay is fixed by given value when fitting

result_cs= Analysis_engine().Cavity_spec(Raw_data_cs,Processed_data_cs,fit_info)
Visualize().Cavity_spec(result_cs,Save_figure,Save_graph_path,id_cs)

    
#%% Update readout frequency -------------------------------------------------------------------------------------------------------------------------
update= True
q= Raw_data_cs.meas_q
if update:
   Update_Readout.R_F(Exper_config,q,result_cs.attrs['fr'])   

#%% Cavity_powerDep_spec -------------------------------------------------------------------------------------------------------------------------

def Cavity_powerDep_spec(ro_span_Hz:int=5e6,ro_p_min:float=0.1,ro_p_max:float=0.7,n_avg:int=1000,f_points:int=200,p_points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    hw_c= Exper_config.device.hardware_config()
    sche_func = One_tone_sche
    ro_f_center = Exper_config.Readout_data.f_bare_guess[q]
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,f_points)
    ro_p_samples = np.linspace(ro_p_min,ro_p_max,p_points)
    freq = ManualParameter(name="frequency")
    ro_pulse_amp = ManualParameter(name="readout_amp")
    spec_sched_kwargs= dict(frequencies=freq,
                            q=q,
                            R_amp=ro_pulse_amp,
                            Exper_config_input=Exper_config,
                            powerDep=True,
                            )
    if run:
        mission=dict(title="One-tone-powerDep",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=2,
                    schedule_info=spec_sched_kwargs,
                    schedule_func=sche_func,
                    first_sweep=freq,
                    second_sweep=ro_pulse_amp,
                    first_samples=ro_f_samples,
                    second_samples=ro_p_samples,
                    single_shot=False,
                    n_avg_or_shots=n_avg,
                    real_imag=False,
                    times=1,
                    add_kwargs={},
                    )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})         
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().S_21(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id   
    else:
        sweep_para1= np.array(ro_f_samples[:n_s])
        sweep_para2= np.array(ro_p_samples[:1])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['R_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None

"""
Single readout pulse for the specific qubit "q".
This measurement sets the default LO and f_bare_guess in "Exper_config" to be LO frequency and bare cavity frequency guess. 
Then, "first sweep" the IF frequency of IQ arbitrary waveform generator with ro_span_Hz.
I.e., "first sweep" the readout frequency range [f_bare_guess-ro_span_Hz , f_bare_guess+ro_span_Hz].
"Second sweep" the readout amplitude.
I.e., range [ro_p_min , ro_p_max].
"""

Raw_data_cps, Process_data_cps, id_cps = Cavity_powerDep_spec(ro_span_Hz = 3e6, # IF frequency span
                                                                ro_p_min = 0.05, # readout amplitude min
                                                                ro_p_max = 1, # readout amplitude max
                                                                n_avg    = 300, # average times
                                                                f_points = 401, # frequency points
                                                                p_points = 11, # power points
                                                                run      = True, # If false, it shows the pulse diagram example in Plotly
                                                                q        = 'q4', # choose the readout condition for the specific qubit
                                                                Save     = False, # save data
                                                                Save_additional_args="PA_off") # additional argument on the beginning of file name

#%%   Plot data: Cavity_powerDep_spec -------------------------------------------------------------------------------------------------------------------------
"""Cavity spectrum fitting (Smith chart) for every readout amplitude.
To fit it correctly, you can give the target loaded quality factor (target_Ql) 
   or optionally "fix" the electrical delay to fit.
"""
Save_figure=True # Without save the data, you can't save the graph
plot_info=dict(data_type= 'Amplitude', # show the 2D map data for 'Amplitude' or 'Phase' 
               linecut=0, # show the linecut fitting for the certain readout amplitude 
               S21_normalize=True, # automatically normalize S21 
               color_bound=True, # 2D map data color bar bound
               bound_value=[0,1]) # 2D map data color bar bound value [lower bound value, upper bound value]
fit_info=dict(target_Ql=5000,electric_delay=None) # if electric_delay != None => electric_delay is fixed by given value when fitting

result_cps= Analysis_engine().Cavity_powerDep_spec(Raw_data_cps,Process_data_cps,fit_info) 
Visualize().Cavity_powerDep_spec(Raw_data_cps,Process_data_cps,result_cps,plot_info,Save_figure,Save_graph_path,id_cps) 
 

#%% Update readout amplitude -------------------------------------------------------------------------------------------------------------------------
update= True 
q= Raw_data_cps.meas_q 
desired_R_amp=0.3
if update: 
    Update_Readout.R_amp(Exper_config,q,desired_R_amp)

#%%  Cavity_FluxDep_spec -------------------------------------------------------------------------------------------------------------------------

def Cavity_FluxDep_spec(ro_span_Hz:int=5e6,flux_min:float=0,flux_max:float=0.3,n_avg:int=1000,f_points:int=200,flux_points:int=200,run:bool=True,target_q:str='q0',meas_q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    hw_c= Exper_config.device.hardware_config()
    sche_func = One_tone_Z_sche   
    ro_f_center = Exper_config.Readout_data.f_bare_guess[meas_q]
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,f_points)
    flux_samples = np.linspace(flux_min,flux_max,flux_points)
    Compensated_Z_dict= Flux_offset_compensation(target_q,flux_samples,Exper_config,Anal_config)
    
    freq = ManualParameter(name="frequency")
    sweep_Z = ManualParameter(name="Z")
    spec_sched_kwargs = dict(frequencies=freq,
                             Z_amp=sweep_Z,
                             target_q=target_q,
                              meas_q=meas_q,
                              R_amp = Exper_config.Readout_data.R_amp,
                              Exper_config_input=Exper_config,
                              powerDep=False,
                              Compensated_Z_dict=Compensated_Z_dict,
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
                second_sweep=sweep_Z,
                first_samples=ro_f_samples,
                second_samples=Compensated_Z_dict[target_q],
                single_shot=False,
                n_avg_or_shots=n_avg,
                real_imag=False,
                times=1,
                add_kwargs=dict(target_q=target_q,
                                meas_q=meas_q,
                                Compensated_Z_dict=Compensated_Z_dict,
                                original_Z_sweep_samples=flux_samples),
                )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})         
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().S_21(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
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
        sweep_para1= np.array(ro_f_samples[:n_s])
        sweep_para2= np.array(Compensated_Z_dict[target_q][:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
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

Raw_data_cfs, Process_data_cfs, id_cfs= Cavity_FluxDep_spec(ro_span_Hz = 1.5e6,
                                                            flux_min    = -0.3,  # dc-offset min 
                                                            flux_max    = 0.1,   # dc-offset max
                                                            n_avg       = 100, # average times
                                                            f_points    = 101, # frequency points
                                                            flux_points = 51,  # dc-offset points
                                                            run         = True,
                                                            target_q    = 'q4',  # bias target qubit
                                                            meas_q      = 'q4',  # readout target qubit
                                                            Save        = False,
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
               linecut=1,  # show the linecut fitting for the certain dc-offset 
               S21_normalize=True, # automatically normalize S21 
               color_bound=True, # 2D map data color bar bound
               bound_value=[0,1]) # 2D map data color bar bound value [lower bound value, upper bound value]
fit_info= dict(target_Ql= 10000,electric_delay=None, # if electric_delay != None => electric_delay is fixed by given value when fitting
               Fitting_on=False, # Turn on flux dependence fitting
               fit_window_data_index= [[0, 11],[11,19]],)  
                #! Two fit_windows indicate [[start_index1,end_index1],[start_index2,end_index2]]
                #! The start_index and end_index are the index of the list of "Pass data" 

result_cfs= Analysis_engine().Cavity_FluxDep_spec(Raw_data_cfs,Process_data_cfs,fit_info)
sweet_Z,sweet_F = Visualize().Cavity_FluxDep_spec(Raw_data_cfs,Process_data_cfs,result_cfs,fit_info, plot_info,Save_figure,Save_graph_path,id_cfs) 

#%%  Update qubit bias point -------------------------------------------------------------------------------------------------------------------------

bias_at_sweet_spot=True # update both bias point and readout frequency at the resonant frequency of sweet spot
operate_sweet_spot_flux_compensation= True #!!!
replace_flux= True #!replace the original bias
sweet_spot_choice_idx= 0 #choose the bias point (the bias information is listed in console)
q=  Raw_data_cfs.meas_q      

if replace_flux==True:
    Update_Z_gate.Zq(Exper_config,q,0)

if bias_at_sweet_spot:
    sweet_spot_offset= sweet_Z[sweet_spot_choice_idx]
    sweet_spot_R_F= sweet_F[sweet_spot_choice_idx]
    Update_Readout.R_F(Exper_config,q,sweet_spot_R_F*1e9)
    #! It will include the initial bias
    if operate_sweet_spot_flux_compensation: 
        Sweet_spot_flux_offset_compensation(Exper_config,Anal_config,q,sweet_spot_offset)
    else:
        initial_bias= Exper_config.Zq_data.Zq[q]
        Update_Z_gate.Zq(Exper_config,q,initial_bias+sweet_spot_offset)



#%% Single_shot_ref_check -------------------------------------------------------------------------------------------------------------------------

def Single_shot_ref_check(shots:int=1000,times:int=1,Thermal_detect:bool=False,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Qubit_SS_sche   
    hw_c= Exper_config.device.hardware_config()
    sched_kwargs = dict(q=q,
                        ini_state='g',
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        Reset_cycle=1
                         )
    
    if run:
        #Reset time setting
        if Active_reset:
            Reset_th= Exper_config.Readout_data.R_duration[q]+Exper_config.Readout_data.R_inte_delay[q]+Exper_config.XY_data.pi_01_Du[q]+TRIGGER_DELAY+2*Active_reset_buffer_time
        else:
            Reset_th=Exper_config.Reset_time

        mission=dict(title="Single_shot_ref_check",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs,
                    schedule_func=sche_func,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=shots,
                    real_imag=True,
                    times=times,
                    add_kwargs=dict(shots=shots,
                                    Thermal_detect=Thermal_detect,
                                    Reset_time=Reset_th,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})         
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Single_shot_1Q(Raw_data)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None

"""
Single readout pulse for the specific qubit "q".
This measurement sets the default readout condition in "Exper_config". 
Perform the single shot readout (prepare the qubit at |g>) with readout shots,
and it can be repeated by "times".
This program provides additional mode "Thermal_detect". 

If Thermal_detect=True,
it provides the effective thermal population (i.e., effective temperature) monitoring by 2D double Gaussian fitting.
The precision of this mode results from the precise threshold information of readout.
You should have the low overlap error and threshold information before doing this.

If Thermal_detect=False,
it provides the readout reference (Ig,Qg) (prepare the qubit at |g>) by 2D single Gaussian fitting. 
By the displacement of IQ original point, the qubit state SNR qubit experiments with the fixed readout condition can be optimized.
All the IQ signal will refer to (Ig,Qg) as the original point. 
We read the "contrast= sqrt((I-Ig)**2+(Q-Qg)**2)" as our signals.
If the user has information of (Ie,Qe), the contrast can be further normalized into population.
"""

Raw_data_ssrc, Process_data_ssrc, id_ssrc = Single_shot_ref_check(shots = 50000, # number of single shot readout 
                                                                times = 1,  # repeated times for the certain number of single shot readout  
                                                                Thermal_detect = False, # additional mode to use, see the argument above.
                                                                Active_reset = False,
                                                                Active_reset_buffer_time=5*1e-6,
                                                                run  = True,
                                                                q    = 'q4',
                                                                Save = False,
                                                                Save_additional_args="PA_off") # additional argument on the beginning of file name


#%% Plot data: Single_shot_ref_check -------------------------------------------------------------------------------------------------------------------------
#! only used in Thermal_detect=True 
q= Raw_data_ssrc.meas_q
Save_figure=True # Without save the data, you can't save the graph
plot_info= dict(linecut=0,
                f01=Exper_config.XY_data.f01[q],  #!
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],  #!
                IQ_e=Exper_config.Acquisition_data.IQ_e[q],  #!
                Reset_time=Raw_data_ssrc.add_kwargs['Reset_time'], #!
                R_integration=Exper_config.Readout_data.R_integration[q], #!
                Realtime=False,total_exp_time=17/60) #!
fit_info=dict(IeQe_guess=Exper_config.Acquisition_data.IQ_e[q]) #!


result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data_ssrc,Process_data_ssrc,fit_info)
Visualize().Single_shot_ref_check(Raw_data_ssrc,Process_data_ssrc,result_ssrc, plot_info,Save_figure,Save_graph_path,id_ssrc)


#%% Update Ig Qg -------------------------------------------------------------------------------------------------------------------------
#! only used in Thermal_detect=False
update= True
q= Raw_data_ssrc.meas_q
if update: 
    if Raw_data_ssrc.add_kwargs['Thermal_detect']==False:
            Update_Acquisition.g_state(Exper_config,q,[result_ssrc['data_fit'][0]['fit_pack'][0],result_ssrc['data_fit'][0]['fit_pack'][1]])



#%% Two_tone_spec -------------------------------------------------------------------------------------------------------------------------

def Two_tone_spec(xyf_span_Hz:int=200e6,xyamp:float=0.02,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,points:int=201,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Two_tone_sche   
    f01_high = Exper_config.XY_data.f01_guess[q]+100*1e6
    f01_samples = np.linspace(f01_high-xyf_span_Hz,f01_high,points)
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=f01_high)
    freq = ManualParameter(name="Frequency")
    spec_sched_kwargs =  dict(frequencies=freq,
                                q=q,
                                spec_amp=xyamp,
                                spec_Du=300*1e-6,
                                Exper_config_input=Exper_config,
                                Active_reset=Active_reset,
                                Active_reset_buffer_time= Active_reset_buffer_time,
                                )
    if run:
        mission =  dict(title="Two_tone_spec",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=None,
                        first_samples=f01_samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                        spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=f01_high,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,
                                        ),
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para= np.array(f01_samples[:n_s])
        spec_sched_kwargs['frequencies']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None

"""
Single readout pulse + single long XY pulse for the specific qubit "q".
Long XY pulse (t>5*T2) prepares the qubit at the mixed state. Default XY pulse duration is 100*1e6
This measurement sets the default f01_guess, all readout and dc-offset condition in "Exper_config".
f01_guess indicates the qubit frequency which you guess. Default LO frequency of XY pulse is given by f_LO = f01_guess+100*1e6.
Then, sweep the IF frequency of XY pulse with xyf_span_Hz.
I.e., sweep the XY frequency range [f01_guess+100*1e6-xyf_span_Hz , f01_guess+100*1e6].
"""

Raw_data_tts, Process_data_tts, id_tts = Two_tone_spec(xyf_span_Hz = 400e6,  # IF frequency span (maximum 500*1e6)
                                                        xyamp       = 0.1, # XY pulse amplitude
                                                        Active_reset = False,
                                                        Active_reset_buffer_time=2*1e-6,
                                                        n_avg       = 150,
                                                        points      = 401,
                                                        run         = True,
                                                        q           = 'q4',
                                                        Save        = False,
                                                        Save_additional_args="PA_off") # additional argument on the beginning of file name

#%% Plot data: Two_tone_spec -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_tts.meas_q
P_rescale=False #normalize contrast to population
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))

result_tts= Analysis_engine().Two_tone_spec(Raw_data_tts,Process_data_tts)
Visualize().Two_tone_spec(Raw_data_tts,Process_data_tts,result_tts, plot_info,Save_figure,Save_graph_path,id_tts) 


#%% Update f01 -------------------------------------------------------------------------------------------------------------------------
update= True 
q= Raw_data_tts.meas_q
if update:
    Revised_f01= result_tts.attrs['f01_fit']
    Update_XY_gate.f01(Exper_config,q,Revised_f01) 

#%% Update f12 -------------------------------------------------------------------------------------------------------------------------
update= True 
q= Raw_data_tts.meas_q
given_f12= result_tts.attrs['f01_fit']

if update:
    Update_XY_gate.f12(Exper_config,q,given_f12)  

#%% Two_tone_powerDep_spec -------------------------------------------------------------------------------------------------------------------------

def Two_tone_powerDep_spec(xyamp_start:float,xyamp_end:float,xyf_LO:float,xyf_span_Hz:float=200e6,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,xyamp_points:int=11,f_points:int=201,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Two_tone_powerDep_sche
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
    f01_samples = np.linspace(xyf_LO-xyf_span_Hz,xyf_LO,f_points)
    freq = ManualParameter(name="frequency")
    xyamp = ManualParameter(name="XY_amp")
    xyamp_samples = np.linspace(xyamp_start,xyamp_end,xyamp_points)
    spec_sched_kwargs =dict(frequencies=freq,
                            q=q,
                            spec_amp=xyamp,
                            spec_Du=100*1e-6,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )

    if run:
        mission =  dict(title="Two_tone_powerDep_spec",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=xyamp,
                        first_samples=f01_samples,
                        second_samples=xyamp_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=xyf_LO,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,
                                        ),
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para1= np.array(f01_samples[:n_s])
        sweep_para2= np.array(xyamp_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['spec_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
    return None, None, None

"""
Single readout pulse + single long XY pulse for the specific qubit "q".
Long XY pulse (t>5*T2) prepares the qubit at the mixed state. Default XY pulse duration is 100*1e6.
This measurement sets the default f01_guess, all readout and dc-offset condition in "Exper_config".
f01_guess indicates the qubit frequency which you guess. 
Then, 'first sweep' the IF frequency of XY pulse with xyf_span_Hz.
I.e., sweep the XY frequency range [f_LO-xyf_span_Hz , f_LO]. Manually set the XY LO frequency f_LO.
"Second sweep" the XY amplitude.
I.e., range [xyamp_start , xyamp_end].
"""

Raw_data_ttps,Process_data_ttps, id_ttps =   Two_tone_powerDep_spec(xyamp_start  = 0, # XY amplitude min
                                                                    xyamp_end    = 1,  # XY amplitude max
                                                                    xyf_LO       = 3.8e9, # XY LO frequency
                                                                    xyf_span_Hz  = 400e6, # IF frequency span (maximum 500*1e6)
                                                                    Active_reset = False,
                                                                    Active_reset_buffer_time=3*1e-6,
                                                                    n_avg        = 100,
                                                                    xyamp_points = 11,  # XY amplitude points
                                                                    f_points     = 201, # frequency points
                                                                    run          = True,
                                                                    q            = 'q0',
                                                                    Save         = False,
                                                                    Save_additional_args="PA_off")  # additional argument on the beginning of file name
#Plot data: Two_tone_powerDep_spec -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_ttps.meas_q
P_rescale=False
plot_info=dict(P_rescale=P_rescale,
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=6, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])

result_ttps= Analysis_engine().Dummy(Raw_data_ttps,Process_data_ttps)
Visualize().Two_tone_powerDep(Raw_data_ttps,Process_data_ttps,result_ttps,plot_info,Save_figure,Save_graph_path,id_ttps)

               

#%% Plot data: Two_tone_powerDep_spec -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_ttps.meas_q
P_rescale=False
plot_info=dict(P_rescale=P_rescale,
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=6, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])

result_ttps= Analysis_engine().Dummy(Raw_data_ttps,Process_data_ttps)
Visualize().Two_tone_powerDep(Raw_data_ttps,Process_data_ttps,result_ttps,plot_info,Save_figure,Save_graph_path,id_ttps)


#%% Zgate_two_tone_spec -------------------------------------------------------------------------------------------------------------------------

def Zgate_two_tone_spec(Z_amp_start:float,Z_amp_end:float,xyf_LO:float,xyf_span_Hz:float=200e6,xyamp:float=0.02,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,Z_points:int=201,f_points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Z_gate_two_tone_sche
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
    f01_samples = np.linspace(xyf_LO-xyf_span_Hz,xyf_LO,f_points)
    freq = ManualParameter(name="frequency")
    Z_bias = ManualParameter(name="Z_bias")
    Z_samples = np.linspace(Z_amp_start,Z_amp_end,Z_points)
    Compensated_Z_dict= Flux_Z_gate_compensation(q,Z_samples,None,Anal_config,False)
    spec_sched_kwargs =dict(frequencies=freq,
                            q = q,
                            Z_amp    = Z_bias,
                            spec_amp = xyamp,
                            spec_Du  = 100*1e-6,
                            Exper_config_input=Exper_config,
                            Compensated_Z_dict=Compensated_Z_dict,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    if run:
        mission =  dict(title="Zgate_Twotone",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=Z_bias,
                        first_samples=f01_samples,
                        second_samples=Compensated_Z_dict[q],
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                        spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=xyf_LO,
                                        Compensated_Z_dict=Compensated_Z_dict,
                                        original_Z_sweep_samples=Z_samples,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time),
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para1= np.array(f01_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None

"""
Single readout pulse + single long XY pulse + single long Z pulse for the specific qubit "q".
Long XY pulse (t>5*T2) prepares the qubit at the mixed state. Default XY pulse duration is 100*1e6.
Long Z pulse overlaps with XY pulse.
This measurement sets the default f01_guess, all readout and dc-offset condition in "Exper_config".
f01_guess indicates the qubit frequency which you guess. 
Then, 'first sweep' the IF frequency of XY pulse with xyf_span_Hz.
I.e., sweep the XY frequency range [f_LO-xyf_span_Hz , f_LO]. Manually set the XY LO frequency f_LO.
"Second sweep" the Z pulse amplitude.
I.e., range [Z_amp_start , Z_amp_end].
"""
#! Due to the limitation of XY IF span (500*1e6 Hz), for a large range qubit versus flux dependence, 
#!     you need to apply the several different XY LO (corresponding to the different XY frequency range) versus changing Z amplitude range.

Raw_data_collect_zt,Process_data_collect_zt,Analysis_result_collect_zt, id_collect_zt =[],[],[],[]
sweep_bias=[np.linspace(-0.08, 0.08, 41)] #! Please fill in Z amplitude range sequence (don't overlap the range)
sweep_LO=[4.8*1e9] #! XY LO frequency with respect to the "sweep_bias"
for i in range(len(sweep_LO)):
    Raw_data_zt,Process_data_zt, id_zt = Zgate_two_tone_spec(Z_amp_start= sweep_bias[i][0], # Z pulse amplitude min
                                                            Z_amp_end   = sweep_bias[i][-1], # Z pulse amplitude max
                                                            xyf_LO      = sweep_LO[i], # XY LO frequency 
                                                            xyf_span_Hz = 500e6, # IF frequency span (maximum 500*1e6)
                                                            xyamp       = 0.05, # XY amplitude
                                                            Active_reset= False,
                                                            Active_reset_buffer_time=2*1e-6,
                                                            n_avg       = 150,
                                                            Z_points    = len(sweep_bias[i]), # Z pulse amplitude points
                                                            f_points    = 401, # XY frequency points
                                                            run  = True,
                                                            q    = 'q0',
                                                            Save = True,
                                                            Save_additional_args="PA_off") # additional argument on the beginning of file name
    Raw_data_collect_zt.append(Raw_data_zt)
    Process_data_collect_zt.append(Process_data_zt)
    id_collect_zt.append(id_zt)


#%% Plot data: Zgate two_tone_spec -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_zt.meas_q
P_rescale=False
plot_info=dict(P_rescale=P_rescale, #normalize contrast to population
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               data_idx=0,  #Index of "sweep_bias or sweep_LO" sequence, then plot the corresponding 2D map
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,0.5])
fit_info=dict(Ec_given=200*1e6, #target Ec while fitting
              fit_window_data_index=[0,0])  #fit_windows indicate [start_index,end_index] for data_idx of "sweep_bias or sweep_LO" sequence

       
for i in range(len(sweep_LO)):
    result_zt= Analysis_engine().Zgate_Twotone(Raw_data_collect_zt[i],Process_data_collect_zt[i])
    Analysis_result_collect_zt.append(result_zt)
Z_f01_info= Visualize().Zgate_Twotone(Raw_data_collect_zt,Process_data_collect_zt,Analysis_result_collect_zt,fit_info,plot_info,Save_figure,Save_graph_path,id_collect_zt)

#%% Update Z_vs_f01_conversion -------------------------------------------------------------------------------------------------------------------------
update= True 
q= Raw_data_zt.meas_q
if update:
    Update_Z_gate_analysis.Z_vs_f01_conversion(Anal_config,q,Z_f01_info)
#! Z_vs_f01_conversion saving format and fitting function
"""
Z_f01_info= dict(Z_bias=Z_bias,fit_data=fit_data,Ec=Ec,Ejmax=Ejmax,m=m,phi_offset=phi_offset,d=d)

def Qubit_spectrum(phi_ex,m,Ejmax,Ec,phi_offset,d):
    phase=m*(phi_ex-phi_offset)
    k=np.sqrt(np.cos(phase)**2+d**2*np.sin(phase)**2) # if squid is asymmetric
    return np.sqrt(8*Ejmax*k*Ec)-Ec
"""

#%%  (Precisely) Update qubit bias point -------------------------------------------------------------------------------------------------------------------------
update= True #! You shouldn't update more than one time in single calibration.
q= Raw_data_zt.meas_q #! Because the new bias point is based on the current bias point.
initial_bias= Exper_config.Zq_data.Zq[q]
operate_sweet_spot_flux_compensation= False #!!!

if update:
    sweet_spot_offset=Anal_config.Zq_gate_data.Z_vs_f01_conversion[q]['sweet_Z']
    if operate_sweet_spot_flux_compensation: 
        Sweet_spot_flux_offset_compensation(Exper_config,Anal_config,q,sweet_spot_offset)
    else:
        initial_bias= Exper_config.Zq_data.Zq[q]
        Update_Z_gate.Zq(Exper_config,q,initial_bias+sweet_spot_offset)




#%% Zgate_two_tone_coupler_spec -------------------------------------------------------------------------------------------------------------------------

def Zgate_two_tone_coupler_spec(Z_amp_start:float,Z_amp_end:float,xyf_LO:float,xyf_max:float,xyf_span_Hz:float=200e6,xyamp:float=0.02,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,Z_points:int=201,f_points:int=200,run:bool=True,Z_target_q:str='q0',XY_target_q:str='q0',meas_q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Z_gate_two_tone_coupler_sche
    hw_c= set_LO_frequency(Exper_config.device,q=meas_q,type='xy',LO_frequency=xyf_LO)
    f01_samples = np.linspace(xyf_max-xyf_span_Hz,xyf_max,f_points)
    freq = ManualParameter(name="frequency")
    Z_bias = ManualParameter(name="Z_bias")
    Z_samples = np.linspace(Z_amp_start,Z_amp_end,Z_points)
    spec_sched_kwargs =dict(frequencies=freq,
                            Z_target_q=Z_target_q,
                            XY_target_q=XY_target_q,
                            meas_q=meas_q,
                            Z_amp    = Z_bias,
                            spec_amp = xyamp,
                            spec_Du  = 200*1e-6,
                            Z_Du= 400*1e-9,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    if run:
        mission =  dict(title="Zgate_two_tone_coupler_spec",
                        meas_q=meas_q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=Z_bias,
                        first_samples=f01_samples,
                        second_samples=Z_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                        spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=xyf_LO,
                                        Z_target_q=Z_target_q,
                                        XY_target_q=XY_target_q,
                                        meas_q=meas_q,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time)
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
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
        sweep_para1= np.array(f01_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None


#! Due to the limitation of XY IF span (500*1e6 Hz), for a large range qubit versus flux dependence, 
#!     you need to apply the several different XY LO (corresponding to the different XY frequency range) versus changing Z amplitude range.

Raw_data_collect_ztc,Process_data_collect_ztc,Analysis_result_collect_ztc, id_collect_ztc =[],[],[],[]
sweep_bias=[np.linspace(-0.18, 0.2, 21)] #! Please fill in Z amplitude range sequence (don't overlap the range)
sweep_F_max=[5.5*1e9]
sweep_LO=[5.5*1e9] #! XY LO frequency with respect to the "sweep_bias"
for i in range(len(sweep_LO)):
    Raw_data_ztc,Process_data_ztc, id_ztc = Zgate_two_tone_coupler_spec(Z_amp_start= sweep_bias[i][0], # Z pulse amplitude min
                                                                        Z_amp_end   = sweep_bias[i][-1], # Z pulse amplitude max
                                                                        xyf_LO      = sweep_LO[i], # XY LO frequency 
                                                                        xyf_max= sweep_F_max[i], # XY sweep max frequency 
                                                                        xyf_span_Hz = 500e6, # IF frequency span (maximum 500*1e6)
                                                                        xyamp       = 1, # XY amplitude
                                                                        Active_reset= False,
                                                                        Active_reset_buffer_time=2*1e-6,
                                                                        n_avg       = 100,
                                                                        Z_points    = len(sweep_bias[i]), # Z pulse amplitude points
                                                                        f_points    = 201, # XY frequency points
                                                                        run  = True,
                                                                        Z_target_q    = 'qc0',  # Z target qubit
                                                                        XY_target_q    = 'q1',  # XY target qubit
                                                                        meas_q      = 'q0',  # readout target qubit
                                                                        Save = False,
                                                                        Save_additional_args="PA_off") # additional argument on the beginning of file name
    Raw_data_collect_ztc.append(Raw_data_ztc)
    Process_data_collect_ztc.append(Process_data_ztc)
    id_collect_ztc.append(id_ztc)



#%% Plot data: Zgate_two_tone_coupler_spec -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_ztc.meas_q
P_rescale=True
plot_info=dict(P_rescale=P_rescale, #normalize contrast to population
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               data_idx=0,  #Index of "sweep_bias or sweep_LO" sequence, then plot the corresponding 2D map
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,0.5])
fit_info=dict(Ec_given=200*1e6, #target Ec while fitting
              fit_window_data_index=[0,0])  #fit_windows indicate [start_index,end_index] for data_idx of "sweep_bias or sweep_LO" sequence

       
for i in range(len(sweep_LO)):
    result_ztc= Analysis_engine().Zgate_Twotone_Coupler(Raw_data_collect_ztc[i],Process_data_collect_ztc[i])
    Analysis_result_collect_ztc.append(result_ztc)
Visualize().Zgate_Twotone_Coupler(Raw_data_collect_ztc,Process_data_collect_ztc,Analysis_result_collect_ztc,fit_info,plot_info,Save_figure,Save_graph_path,id_collect_ztc)
