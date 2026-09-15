from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%%  Ramsey_charge_parity -------------------------------------------------------------------------------------------------------------------------
def Ramsey_charge_parity(detuning:float,timeinterval:float,timestep:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    New_fxy= Exper_config.XY_data.f01[q]+detuning
    LO= New_fxy + Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    samples = np.linspace(0,timeinterval*timestep,timestep+1)
    sche_func= Ramsey_sche

    sched_kwargs = dict(q=q,
                        New_fxy=New_fxy,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="Ramsey_charge_parity",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_free_Du,
                        second_sweep=None,
                        first_samples=samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=times,
                        add_kwargs=dict(f_xy='%E' %sched_kwargs['New_fxy'],
                                        detuning=detuning,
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
        sweep_para= np.array(samples[:n_s])
        sched_kwargs['freeduration']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None

"""
Single readout pulse + two pi_2 pulses for the specific qubit "q".
About more detail physics, please see the paper.
This measurement sets the default pi pulse information, all readout and dc-offset condition in "Exper_config".
Then, sweep the free evolution time between two pi_2 pulses.
I.e., range [0 , timeinterval*timestep].
"""    

Raw_data_ramsey_cp, Process_data_ramsey_cp, id_ramsey_cp  = Ramsey_charge_parity(detuning     =  0.15e6, # detuning span of pi_2 pulses with the default f01
                                                                                timeinterval = 0.4*1e-6, # free evolution time interval
                                                                                timestep     = 200, # free evolution timesteps
                                                                                Active_reset= True,
                                                                                Active_reset_buffer_time=2*1e-6,
                                                                                n_avg        = 300,
                                                                                run          = True,
                                                                                q            = 'q3',
                                                                                times        = 10,  # repeated times 
                                                                                Save         = False, 
                                                                                Save_additional_args="PA_off") #steps q0:0.4,150, q1:0.3,150 # detuning q0:0.1e6, q1:0.5e6



#%%  Plot data: Ramsey_charge_parity -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ramsey_cp.meas_q
P_rescale=True
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                ng_precise_normalize=False,precise_max_delta_f01=0.12*1e6,
                Realtime=False,total_exp_time=74/60)

result_ramsey_cp= Analysis_engine().Ramsey_charge_parity(Raw_data_ramsey_cp,Process_data_ramsey_cp)
Ave_detune_ramsey_cp= Visualize().Ramsey_charge_parity(Raw_data_ramsey_cp,Process_data_ramsey_cp,result_ramsey_cp, plot_info,Save_figure,Save_graph_path,id_ramsey_cp) 

#%%  Update f01_bar frequency -------------------------------------------------------------------------------------------------------------------------
q= Raw_data_ramsey_cp.meas_q

update= True        

if update:        
   Update_Charge_parity_analysis.f01_bar(Anal_config,q, Exper_config.XY_data.f01[q]-Ave_detune_ramsey_cp)



#%% Ramsey_charge_parity_versus_ng -------------------------------------------------------------------------------------------------------------------------

def Ramsey_charge_parity_versus_ng(detuning:float,timeinterval:float,timestep:float,ng_min:float=0,ng_max:float=0.3,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,ng_points:int=200,run:bool=True,use_Z_port:str='q0',q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    New_fxy= Exper_config.XY_data.f01[q]+detuning
    LO= New_fxy + Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    samples = np.linspace(0,timeinterval*timestep,timestep+1)
    ng_samples = np.linspace(ng_min,ng_max,ng_points)
    ng_offset = flux_settable_map[use_Z_port]
    sche_func= Ramsey_sche

    sched_kwargs = dict(q=q,
                        New_fxy=New_fxy,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="Ramsey_charge_parity_versus_ng",
                meas_q=q,
                quantum_device_input=Exper_config.device,
                meas_ctrl=meas_ctrl,
                sweep_degree=2,
                schedule_info=sched_kwargs,
                schedule_func=sche_func,
                first_sweep=Para_free_Du,
                second_sweep=ng_offset,
                first_samples=samples,
                second_samples=ng_samples,
                single_shot=False,
                n_avg_or_shots=n_avg,
                real_imag=True,
                times=1,
                add_kwargs=dict(f_xy='%E' %sched_kwargs['New_fxy'],
                                detuning=detuning,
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
        initial_bias= Exper_config.Zq_data.Zq[use_Z_port]
        Update_Z_gate.Zq(Exper_config,use_Z_port,initial_bias)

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
        sweep_para= np.array(samples[:n_s])
        sched_kwargs['freeduration']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None



Raw_data_ramsey_cp_ng, Process_data_ramsey_cp_ng, id_ramsey_cp_ng= Ramsey_charge_parity_versus_ng (detuning     = 0.1e6, # detuning span of pi_2 pulses with the default f01
                                                                                                    timeinterval = 0.1*1e-6, # free evolution time interval
                                                                                                    timestep     = 100, # free evolution timesteps
                                                                                                    ng_min    = -0.8, # dc-offset min
                                                                                                    ng_max    = 1.2, # dc-offset max
                                                                                                    Active_reset=False,
                                                                                                    Active_reset_buffer_time=3*1e-6,
                                                                                                    n_avg       = 200, 
                                                                                                    ng_points = 21, 
                                                                                                    run         = True,
                                                                                                    use_Z_port  = 'q2',
                                                                                                    q           = 'q2',
                                                                                                    Save        = False,
                                                                                                    Save_additional_args="PA_off") 

#%%  Plot data: Ramsey_charge_parity_versus_ng -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ramsey_cp_ng.meas_q
P_rescale=False

anal_info= dict(f01=Exper_config.XY_data.f01[q],
                f_guess=0.55)
plot_info= dict(linecut=-1,
                P_rescale=P_rescale,
                Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                )

result_ramsey_cp_ng= Analysis_engine().Ramsey_charge_parity_versus_ng(Raw_data_ramsey_cp_ng,Process_data_ramsey_cp_ng,anal_info)
Ramsey_cp_ng_info= Visualize().Ramsey_charge_parity_versus_ng(Raw_data_ramsey_cp_ng,Process_data_ramsey_cp_ng,result_ramsey_cp_ng, plot_info,Save_figure,Save_graph_path,id_ramsey_cp_ng) 


#%%  Update f01_bar frequency by ng calibration -------------------------------------------------------------------------------------------------------------------------
q= Raw_data_ramsey_cp_ng.meas_q

update= True        

if update:        
   Update_Charge_parity_analysis.f01_bar(Anal_config,q, Exper_config.XY_data.f01[q]+Ave_detune_ramsey_cp)



#%% Charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

def Charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args):
    save_time_info={}
    q= Monitor_args['q']
    New_fxy= Charge_parity_args['Ave_f01']
    scrambling_amp= Charge_parity_args['scrambling_amp']
    single_exp_time=Charge_parity_args['single_exp_time']
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    ringdown=Charge_parity_args['ringdown']
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']

    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t2 = np.linspace(0,Ramsey_args['timeinterval']*Ramsey_args['timestep'],Ramsey_args['timestep']+1)
    #schedule setting
    sche_func_t2 = Ramsey_sche 
    sche_func_cp = Pi_odd_SS_sche
    sched_kwargs_t2 = dict(q=q,
                            New_fxy=New_fxy,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
    sched_kwargs_cp = dict(q=q,
                           Delay_time=0,#initial value
                           freeDu=0, #initial value
                            New_fxy=New_fxy,
                            ringdown=ringdown,
                            scrambling_amp=scrambling_amp,
                            Exper_config_input=Exper_config,
                            )
    #mission setting
    mission_t2=dict(title="Ramsey_charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2['New_fxy'],
                                    detuning=0,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,),
                    )
    mission_cp=dict(title="Charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_cp,
                    schedule_func=sche_func_cp,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Charge_parity_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(shots=Charge_parity_args['shots'],
                                    ringdown=ringdown,
                                    scrambling_amp=scrambling_amp,
                                    f_xy='%E' %sched_kwargs_cp['New_fxy'],
                                    single_exp_time=single_exp_time,
                                    times=Monitor_args['times'],
                                    ),
                    )
    #Experiment execution 
    Raw_data_cp_collect,Raw_data_t2_collect=[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})

    dict_in = Save_format(paths, q, "Charge_parity_switching_monitor", save_time_info, hw_c, Exper_config, Anal_config, None)
    id = Init_Split_Exp(dict_in)

    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))
        Raw_data_t2= Measurement_Master(mission_t2)
        Raw_data_t2.Run(multiplexed=False,active_reset=Active_reset)
        Process_data_t2= Data_processing().Contrast_1Q(Raw_data_t2,Exper_config.Acquisition_data.IQ_g)
        result_ramsey= Analysis_engine().Ramsey(Raw_data_t2,Process_data_t2)
        #Use f01_bar as the pi_2 pulse frequency of Ramsey experiments
        Delta_f01= result_ramsey['Real_detune'][0]
        if Delta_f01==0:
            m=1
        else:
            m= round(round((1/(4*Delta_f01))*1e9)/4) # 4ns grid time resolution rounding
        free_Du= 4*m*1e-9
        Max_free_Du= single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-40*1e-9
        if free_Du<Max_free_Du:
            mission_cp['schedule_info']['freeDu']= free_Du
            mission_cp['schedule_info']['Delay_time']=  single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-free_Du
        else:
            mission_cp['schedule_info']['freeDu']= Max_free_Du
            mission_cp['schedule_info']['Delay_time']=  single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-Max_free_Du

        mission_cp['add_kwargs']['Min_Delta_f01']= 1/Max_free_Du/4
        Raw_data_cp= Measurement_Master(mission_cp)
        Raw_data_cp.Run(multiplexed=False,default_num_channels=2)

        if Monitor_args['Save'] is True:
            mission_t2_for_save = mission_Save(mission_t2)
            mission_cp_for_save = mission_Save(mission_cp)
            Save_Round_to_Mongo(dict_in, id, i, [Raw_data_t2.data_save[0],Raw_data_cp.data_save[0],mission_t2_for_save,mission_cp_for_save])
        else:

            Raw_data_t2_collect.append(Raw_data_t2.data_save[0])
            Raw_data_cp_collect.append(Raw_data_cp.data_save[0])
        
        #pulse_preview(Exper_config.device,sche_func_cp,mission_cp['schedule_info'])

    end_time = datetime.now()
    save_time_info.update({"Exp_end_time": end_time})

    if Monitor_args['Save']:
        Finish_Split_Exp(dict_in, id, end_time)
        
        _, _, Raw_data_groups = Retrieve_exp(id, dict_in['Database_file_path'])
        
        Raw_data_t2_collect = Raw_data_groups[0]
        Raw_data_cp_collect = Raw_data_groups[1]
        mission_t2_for_retr = Raw_data_groups[2]
        mission_cp_for_retr = Raw_data_groups[3]
        Save_data_t2 = Measurement_Save(mission_t2_for_retr[0], Raw_data_t2_collect)
        Save_data_cp = Measurement_Save(mission_cp_for_retr[0], Raw_data_cp_collect)

        title = 'Charge_parity_switching_monitor'
        Save_additional_args = Monitor_args['Save_additional_args'] + '_'
        Write_txt(Save_graph_path, q, Save_additional_args + title, id, start_time, end_time)
    else:
        id = None
        Save_data_t2 = Measurement_Save(mission_t2, Raw_data_t2_collect)
        Save_data_cp = Measurement_Save(mission_cp, Raw_data_cp_collect)



    Process_data_cp = Data_processing().Charge_parity_map_M1M2(Save_data_cp)
    Process_data_t2 = Data_processing().Contrast_1Q(Save_data_t2, Exper_config.Acquisition_data.IQ_g)
    
    Save_data_collect.update(dict(Charge_parity=Save_data_cp, Ramsey=Save_data_t2))
    Process_data_collect.update(dict(Charge_parity=Process_data_cp, Ramsey=Process_data_t2))

    Exper_config.get_All_info(q)

    return Save_data_collect, Process_data_collect, id

#q1   0.3*1e-6, 250, exp_time  20000*1e-6
#q2   0.8*1e-6, 250, exp_time  20000*1e-6
#q3   0.8*1e-6, 250, exp_time  20000*1e-6  

Monitor_args = dict(q='q3', 
                    times=15, 
                    Active_reset=True, #! Only for Ramsey
                    Active_reset_buffer_time=2*1e-6,
                    Save_additional_args="Scrambling_amp_0",
                    Save=True)    
Ramsey_args= dict(timeinterval  = 0.8*1e-6,
                 timestep      = 250,
                 n_avg         = 300)
Charge_parity_args = dict(ringdown   = 3*1e-6,
                          scrambling_amp= 0, #0, 0.1,0.15,0.2
                            shots      = 10000, 
                            Ave_f01    = Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                            single_exp_time=20000*1e-6)


Raw_data_ch_mo, Process_data_ch_mo, id_ch_mo= Charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args)


#%% Plot data: Charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ch_mo['Charge_parity'].meas_q

P_rescale=True

anal_info= dict(f01=Exper_config.XY_data.f01[q],
                pi_01_Du=Exper_config.XY_data.pi_01_Du[q],
                R_integration=Exper_config.Readout_data.R_integration[q], 
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
                IQ_e=Exper_config.Acquisition_data.IQ_e[q],  
                IQ_f=Exper_config.Acquisition_data.IQ_f[q],  
                IQ_d=Exper_config.Acquisition_data.IQ_d[q],
                analysis_cloud_number=2,
                precise_max_delta_f01=0.0335*1e6, #q1: 0.1065*1e6 q2: 0.0286*1e6  q3: 0.0335*1e6
                Delta_ng_thres=0.04,
                min_ng_thres=0,
                max_ng_thres=0.24,
                HMM_analysis_on=True,
                ) 
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=31/60) 

result_ramsey_ch_mo= Analysis_engine().Ramsey(Raw_data_ch_mo['Ramsey'],Process_data_ch_mo['Ramsey'])
result_cps_ch_mo= Analysis_engine().Charge_parity_switching(Process_data_ch_mo['Charge_parity'],anal_info)
Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ch_mo['Ramsey'],Process_data_ch_mo['Ramsey'],result_ramsey_ch_mo, plot_info,Save_figure,Save_graph_path,id_ch_mo) 
Visualize().Charge_parity_switching(Raw_data_ch_mo['Charge_parity'],Process_data_ch_mo['Charge_parity'],result_cps_ch_mo,result_ramsey_ch_mo, anal_info, plot_info,Save_figure,Save_graph_path,id_ch_mo)


#%% Correlation_charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

def Correlation_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args):
    save_time_info={}
    q= Monitor_args['q']
    New_fxy= Charge_parity_args['Ave_f01']
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    ringdown=Charge_parity_args['ringdown']
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']

    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t2 = np.linspace(0,Ramsey_args['timeinterval']*Ramsey_args['timestep'],Ramsey_args['timestep']+1)
    correlation_time_samples = Charge_parity_args['tf']

    #schedule setting
    sche_func_t2 = Ramsey_sche 
    sche_func_cp = Correlation_pi_odd_SS_sche
    sched_kwargs_t2 = dict(q=q,
                            New_fxy=New_fxy,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
    sched_kwargs_cp =  dict(q=q,
                            Correlation_time=0, #initial value
                            freeDu=0, #initial value
                            gap=0,  #initial value
                            New_fxy=New_fxy,
                            ringdown=ringdown,
                            Exper_config_input=Exper_config,
                            )
    #mission setting
    mission_t2=dict(title="Ramsey_charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2['New_fxy'],
                                    detuning=0,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,),
                    )
    mission_cp=dict(title="Correlation charge parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_cp,
                    schedule_func=sche_func_cp,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Charge_parity_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(shots=Charge_parity_args['shots'],
                                    ringdown=ringdown,
                                    correlation_time_samples=correlation_time_samples,
                                    f_xy='%E' %sched_kwargs_cp['New_fxy'],
                                    single_exp_time=Charge_parity_args['single_exp_time'],
                                    times=Monitor_args['times'],
                                    ),
                    )
    #Experiment execution 
    Raw_data_cp_collect,Raw_data_t2_collect=[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})
    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))

        Raw_data_t2= Measurement_Master(mission_t2)
        Raw_data_t2.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t2_collect.append(Raw_data_t2.data_save[0])
        Process_data_t2= Data_processing().Contrast_1Q(Raw_data_t2,Exper_config.Acquisition_data.IQ_g)
        result_ramsey= Analysis_engine().Ramsey(Raw_data_t2,Process_data_t2)
        #Use f01_bar as the pi_2 pulse frequency of Ramsey experiments
        Delta_f01= result_ramsey['Real_detune'][0]
        m= round(round((1/(4*Delta_f01))*1e9)/4) # 4ns grid time resolution rounding
        free_Du= 4*m*1e-9
        Max_free_Du= Charge_parity_args['single_exp_time']-2*(Exper_config.XY_data.pi_01_Du[q]+
                                                                Exper_config.Readout_data.R_duration[q]+
                                                                ringdown)
        if free_Du<Max_free_Du:
            mission_cp['schedule_info']['freeDu']= free_Du
            mission_cp['schedule_info']['gap']=  Max_free_Du-free_Du
        else:
            mission_cp['schedule_info']['freeDu']= Max_free_Du
            mission_cp['schedule_info']['gap']=  0
            
        mission_cp['add_kwargs']['Min_Delta_f01']= 1/Max_free_Du/4
        Raw_data_tau=[]
        for j in range(len(correlation_time_samples)):
            print("\033[32m Correlation time sweep idx= %.0f  \033[0m" %(j))
            mission_cp['schedule_info']['Correlation_time']= correlation_time_samples[j]
            Raw_data_cp= Measurement_Master(mission_cp)
            Raw_data_cp.Run(multiplexed=False,default_num_channels=2)
            Raw_data_tau.append(Raw_data_cp.data_save[0])
        Raw_data_cp_collect.append(Raw_data_tau) 

    
    Save_data_t2= Measurement_Save(mission_t2,Raw_data_t2_collect)
    Save_data_cp= Measurement_Save(mission_cp,Raw_data_cp_collect)
    Process_data_cp=Data_processing().Correlation_charge_parity_map(Save_data_cp)
    Process_data_t2= Data_processing().Contrast_1Q(Save_data_t2,Exper_config.Acquisition_data.IQ_g)
    
    Save_data_collect.update(dict(Charge_parity=Save_data_cp,
                                  Ramsey=Save_data_t2))
    Process_data_collect.update(dict(Charge_parity=Process_data_cp,
                                    Ramsey=Process_data_t2))
    Exper_config.get_All_info(q)
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if Monitor_args['Save'] is True:
        title='Correlation_charge_parity_switching_monitor'
        Save_additional_args= Monitor_args['Save_additional_args']
        Save_additional_args+='_'
        id= Save_to_Mongo_in_chunk(Save_format(paths,q,Save_additional_args+title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
        Write_txt(Save_graph_path,q,Save_additional_args+title,id,start_time,end_time)
    else: 
        id=None
    return Save_data_collect, Process_data_collect, id


Monitor_args = dict(q='q1',
                    times=40,
                    Active_reset=True, #! Only for Ramsey
                    Active_reset_buffer_time=2*1e-6,
                    Save_additional_args="PA_off",
                    Save=True)    
Ramsey_args= dict(timeinterval  = 0.5*1e-6,
                 timestep      = 150,
                 n_avg         = 200,)

Charge_parity_args_1 = dict(ringdown   = 2*1e-6,
                          shots      = 10000, 
                          tf= np.linspace(0,500*1e-6,51),
                          Ave_f01    =  Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=35*1e-6)

Charge_parity_args_2 = dict(ringdown   = 2*1e-6,
                          shots      = 10000, 
                          tf= np.array([1000,2000,4000,8000])*1e-6,
                          Ave_f01    =  Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=35*1e-6)

Charge_parity_args_3 = dict(ringdown   = 2*1e-6,
                          shots      = 10000, 
                          tf= np.array([10000,12500])*1e-6,
                          Ave_f01    =  Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=35*1e-6)

Charge_parity_args_4 = dict(ringdown   = 2*1e-6,
                          shots      = 10000, 
                          tf= np.array([15000,17500])*1e-6,
                          Ave_f01    =  Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=35*1e-6)



Raw_data_ccp_mo_1, Process_data_ccp_mo_1, id_ccp_mo_1= Correlation_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args_1)
Raw_data_ccp_mo_2, Process_data_ccp_mo_2, id_ccp_mo_2= Correlation_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args_2)
Raw_data_ccp_mo_3, Process_data_ccp_mo_3, id_ccp_mo_3= Correlation_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args_3)
Raw_data_ccp_mo_4, Process_data_ccp_mo_4, id_ccp_mo_4= Correlation_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args_4)

#%% Plot data: Correlation_charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ccp_mo_1['Charge_parity'].meas_q

P_rescale=False

anal_info= dict(f01=Exper_config.XY_data.f01[q],
                pi_01_Du=Exper_config.XY_data.pi_01_Du[q],
                R_integration=Exper_config.Readout_data.R_integration[q], 
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
                IQ_e=Exper_config.Acquisition_data.IQ_e[q], 
                Delta_f01_thres=0.02*1e6,
                central_deviation_thres=0.5*0.001070037741,
                sigma=0.001070037741,
                ini_rates_guess=np.array([1/70,1/0.153,1/6,1/40,1/2.5,1/8])*1e3,
                rate_lower_bound=np.array([0,0,0,0,0,0])*1e3,
                rate_upper_bound=np.array([1/40,1/0.1,1/5,1/35,1/2,1/5])*1e3,
                error_lower_bound=[0,0,0,0,0,0],
                ini_err_guess=[0.008,0.01,0.005,0.005,0.01,0.1],
                error_upper_bound=[0.01,0.01,0.01,0.01,0.01,0.1],
                )
plot_info= dict(linecut=0,
                freeDu_idx=1,
                times_idx=3,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=31/60) 

Raw_data_ccp_mo_list= [Raw_data_ccp_mo_1,Raw_data_ccp_mo_2,Raw_data_ccp_mo_3,Raw_data_ccp_mo_4]
Process_data_ccp_mo_list= [Process_data_ccp_mo_1,Process_data_ccp_mo_2,Process_data_ccp_mo_3,Process_data_ccp_mo_4]
id_ccp_mo_list= [id_ccp_mo_1,id_ccp_mo_2,id_ccp_mo_3,id_ccp_mo_4]
result_cps_ccp_mo_list= []

for i in range(len(Raw_data_ccp_mo_list)):
    result_ramsey_ccp_mo= Analysis_engine().Ramsey(Raw_data_ccp_mo_list[i]['Ramsey'],Process_data_ccp_mo_list[i]['Ramsey'])
    result_cps_ccp_mo= Analysis_engine().Correlation_charge_parity_switching(Raw_data_ccp_mo_list[i]['Charge_parity'],Process_data_ccp_mo_list[i]['Charge_parity'],anal_info)
    Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ccp_mo_list[i]['Ramsey'],Process_data_ccp_mo_list[i]['Ramsey'],result_ramsey_ccp_mo, plot_info,Save_figure,Save_graph_path,id_ccp_mo_list[i]) 
    result_cps_ccp_mo_list.append(Visualize().Correlation_charge_parity_switching(Raw_data_ccp_mo_list[i]['Charge_parity'],Process_data_ccp_mo_list[i]['Charge_parity'],result_cps_ccp_mo,result_ramsey_ccp_mo, anal_info, plot_info,Save_figure,Save_graph_path,id_ccp_mo_list[i]))

#%%
Visualize().Correlation_charge_parity_switching_combined(result_cps_ccp_mo_list[:2],anal_info,Save_figure,Save_graph_path,id_ccp_mo_list)


#%% Charge_parity_switching_monitor_2Q -------------------------------------------------------------------------------------------------------------------------

def Charge_parity_switching_monitor_2Q(Monitor_args,Ramsey_args_Q1,Ramsey_args_Q2,Charge_parity_args):
    save_time_info={}
    meas_q= Monitor_args['meas_q']
    Readout_voltage_overflow_shielder(Exper_config,meas_q)
    Reset_ini= Exper_config.Reset_time
    New_fxy_Q1= Charge_parity_args['Ave_f01_Q1']
    New_fxy_Q2= Charge_parity_args['Ave_f01_Q2']
    for q in meas_q:
        LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
        hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
        #Readout and readout integration pulse end time alignment
        Update_Readout.R_duration(Exper_config,q,Exper_config.Readout_data.R_integration[q]+Exper_config.Readout_data.R_inte_delay[q])
    ringdown=Charge_parity_args['ringdown']
    #Reset time setting
    Reset_t2_Q1=Ramsey_args_Q1['Reset_time']
    Reset_t2_Q2=Ramsey_args_Q2['Reset_time']
    #Sweep parameters setting
    Para_free_Du_Q1 = ManualParameter(name="free_Duration")
    free_Du_samples_t2_Q1 = np.linspace(0,Ramsey_args_Q1['timeinterval']*Ramsey_args_Q1['timestep'],Ramsey_args_Q1['timestep']+1)
    Para_free_Du_Q2 = ManualParameter(name="free_Duration")
    free_Du_samples_t2_Q2 = np.linspace(0,Ramsey_args_Q2['timeinterval']*Ramsey_args_Q2['timestep'],Ramsey_args_Q2['timestep']+1)
    #schedule setting
    sche_func_t2 = Ramsey_sche 
    sche_func_cp = Pi_odd_SS_2Q_sche
    hw_c= Exper_config.device.hardware_config()
    sched_kwargs_t2_Q1  =  dict(q=meas_q[0],
                                pi_amp=Exper_config.XY_data.pi_01_amp,
                                pi_Du=Exper_config.XY_data.pi_01_Du,
                                New_fxy=New_fxy_Q1,
                                freeduration=Para_free_Du_Q1,
                                R_amp         = Exper_config.Readout_data.R_amp,
                                R_duration    = Exper_config.Readout_data.R_duration,
                                R_integration = Exper_config.Readout_data.R_integration,
                                R_inte_delay  = Exper_config.Readout_data.R_inte_delay,
                                )
    sched_kwargs_t2_Q2  =  dict(q=meas_q[1],
                                pi_amp=Exper_config.XY_data.pi_01_amp,
                                pi_Du=Exper_config.XY_data.pi_01_Du,
                                New_fxy=New_fxy_Q2,
                                freeduration=Para_free_Du_Q2,
                                R_amp         = Exper_config.Readout_data.R_amp,
                                R_duration    = Exper_config.Readout_data.R_duration,
                                R_integration = Exper_config.Readout_data.R_integration,
                                R_inte_delay  = Exper_config.Readout_data.R_inte_delay,
                                )
    sched_kwargs_cp =  dict(q=meas_q,
                            freeDu_Q1=0, #initial value
                            freeDu_Q2=0, #initial value
                            New_fxy_Q1=New_fxy_Q1,
                            New_fxy_Q2=New_fxy_Q2,
                            ringdown=ringdown,
                            pi_amp=Exper_config.XY_data.pi_01_amp,
                            pi_Du=Exper_config.XY_data.pi_01_Du,
                            R_amp         = Exper_config.Readout_data.R_amp,
                            R_duration    = Exper_config.Readout_data.R_duration,
                            R_integration = Exper_config.Readout_data.R_integration,
                            R_inte_delay  = Exper_config.Readout_data.R_inte_delay,
                            )
    #mission setting
    mission_t2_Q1=dict(title="Ramsey_charge_parity",
                    meas_q=meas_q[0],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_Q1,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du_Q1,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2_Q1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args_Q1['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_Q1['New_fxy'],
                                    detuning=0,
                                    Reset_time=Reset_t2_Q1),
                    )
    mission_t2_Q2=dict(title="Ramsey_charge_parity",
                    meas_q=meas_q[1],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_Q2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du_Q2,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2_Q2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args_Q2['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_Q2['New_fxy'],
                                    detuning=0,
                                    Reset_time=Reset_t2_Q2),
                    )
    mission_cp=dict(title="Charge_parity_2Q",
                    meas_q=str(meas_q),
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_cp,
                    schedule_func=sche_func_cp,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Charge_parity_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(shots=Charge_parity_args['shots'],
                                    ringdown=ringdown,
                                    f_xy_Q1='%E' %sched_kwargs_cp['New_fxy_Q1'],
                                    f_xy_Q2='%E' %sched_kwargs_cp['New_fxy_Q2'],
                                    single_exp_time=Charge_parity_args['single_exp_time'],
                                    ),
                    )
    #Experiment execution 
    Raw_data_cp_collect_Q1,Raw_data_cp_collect_Q2,Raw_data_t2_collect_Q1,Raw_data_t2_collect_Q2= [],[],[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})
    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))

        Update_Reset_time.Reset(Exper_config,Reset_t2_Q1)
        Raw_data_t2_Q1= Measurement_Master(mission_t2_Q1)
        Raw_data_t2_Q1.Run(multiplexed=False)
        Raw_data_t2_collect_Q1.append(Raw_data_t2_Q1.data_save[0])
        Process_data_t2_Q1= Data_processing().Contrast_1Q(Raw_data_t2_Q1,Exper_config.Acquisition_data.IQ_g)
        result_ramsey_Q1= Analysis_engine().Ramsey(Raw_data_t2_Q1,Process_data_t2_Q1)

        Update_Reset_time.Reset(Exper_config,Reset_t2_Q2)
        Raw_data_t2_Q2= Measurement_Master(mission_t2_Q2)
        Raw_data_t2_Q2.Run(multiplexed=False)
        Raw_data_t2_collect_Q2.append(Raw_data_t2_Q2.data_save[0])
        Process_data_t2_Q2= Data_processing().Contrast_1Q(Raw_data_t2_Q2,Exper_config.Acquisition_data.IQ_g)
        result_ramsey_Q2= Analysis_engine().Ramsey(Raw_data_t2_Q2,Process_data_t2_Q2)

        #Use f01_bar as the pi_2 pulse frequency of Ramsey experiments
        Delta_f01_Q1= result_ramsey_Q1['Real_detune'][0]
        m_Q1= round(round((1/(4*Delta_f01_Q1))*1e9)/4) # 4ns grid time resolution rounding
        free_Du_Q1= 4*m_Q1*1e-9
        Delta_f01_Q2= result_ramsey_Q2['Real_detune'][0]
        m_Q2= round(round((1/(4*Delta_f01_Q2))*1e9)/4) # 4ns grid time resolution rounding
        free_Du_Q2= 4*m_Q2*1e-9

        Reset_cp= Charge_parity_args['single_exp_time']-Exper_config.Readout_data.R_integration[meas_q[0]]

        if free_Du_Q1<(Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[0]]):
            mission_cp['schedule_info']['freeDu_Q1']= free_Du_Q1

            if free_Du_Q2<(Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[1]]):
                mission_cp['schedule_info']['freeDu_Q2']= free_Du_Q2
            else:
                mission_cp['schedule_info']['freeDu_Q2']= Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[1]]
        else:
            mission_cp['schedule_info']['freeDu_Q1']= Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[0]]

            if free_Du_Q2<(Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[1]]):
                mission_cp['schedule_info']['freeDu_Q2']= free_Du_Q2
            else:
                mission_cp['schedule_info']['freeDu_Q2']= Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[1]]


        mission_cp['add_kwargs']['Min_Delta_f01_Q1']= 1/(Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[0]])/4
        mission_cp['add_kwargs']['Min_Delta_f01_Q2']= 1/(Reset_cp-ringdown-2*Exper_config.XY_data.pi_01_Du[meas_q[1]])/4

        Update_Reset_time.Reset(Exper_config,Reset_cp)
        Raw_data_cp= Measurement_Master(mission_cp)
        Raw_data_cp.Run(multiplexed=True)
        Raw_data_cp_collect_Q1.append(Raw_data_cp.data_save[0][:2])
        Raw_data_cp_collect_Q2.append(Raw_data_cp.data_save[0][2:]) 
        #pulse_preview(Exper_config.device,sche_func_cp,mission_cp['schedule_info'])
        
    Save_data_t2_Q1= Measurement_Save(mission_t2_Q1,Raw_data_t2_collect_Q1)
    Save_data_t2_Q2= Measurement_Save(mission_t2_Q2,Raw_data_t2_collect_Q2)
    Save_data_cp_Q1= Measurement_Save(mission_cp,Raw_data_cp_collect_Q1)
    Save_data_cp_Q2= Measurement_Save(mission_cp,Raw_data_cp_collect_Q2)
    Process_data_cp_Q1=Data_processing().Single_shot_2Q(Save_data_cp_Q1)
    Process_data_cp_Q2=Data_processing().Single_shot_2Q(Save_data_cp_Q2)
    Process_data_t2_Q1= Data_processing().Contrast_1Q(Save_data_t2_Q1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2_Q2= Data_processing().Contrast_1Q(Save_data_t2_Q2,Exper_config.Acquisition_data.IQ_g)
    
    Save_data_collect.update(dict(Charge_parity={meas_q[0]:Save_data_cp_Q1,meas_q[1]:Save_data_cp_Q2},
                                  Ramsey={meas_q[0]:Save_data_t2_Q1,meas_q[1]:Save_data_t2_Q2},))
    Process_data_collect.update(dict(Charge_parity={meas_q[0]:Process_data_cp_Q1,meas_q[1]:Process_data_cp_Q2},
                                     Ramsey={meas_q[0]:Process_data_t2_Q1,meas_q[1]:Process_data_t2_Q2},))
    
    Exper_config.get_All_info(meas_q[0])
    Exper_config.get_All_info(meas_q[1])
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    Update_Reset_time.Reset(Exper_config,Reset_ini)
    if Monitor_args['Save'] is True:
        title='Charge_parity_switching_monitor_2Q'
        Save_additional_args= Monitor_args['Save_additional_args']
        Save_additional_args+='_'
        id= Save_to_Mongo_in_chunk(Save_format(paths,meas_q[0]+meas_q[1],Save_additional_args+title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
        Write_txt(Save_graph_path,meas_q[0]+meas_q[1],Save_additional_args+title,id,start_time,end_time)
    else: 
        id=None
    return Save_data_collect, Process_data_collect, id

#! meas_q indicates [Q1,Q2] 
#! Monitor two qubits delta_f01 and thier charge parity switching rate
Monitor_args = dict(meas_q=['q0','q1'], 
                    times=150,
                    Save_additional_args="PA_off",
                    Save=True)    
Ramsey_args_Q1= dict(timeinterval  = 0.1*1e-6,
                    timestep      = 100,
                    n_avg         = 300, 
                    Reset_time    = 1500*1e-6)
Ramsey_args_Q2= dict(timeinterval  = 0.1*1e-6,
                    timestep      = 100,
                    n_avg         = 300, 
                    Reset_time    = 1500*1e-6)
Charge_parity_args = dict(ringdown   = 3*1e-6,
                        shots      = 10000, 
                        Ave_f01_Q1  = Anal_config.Charge_parity_data.f01_bar[Monitor_args['meas_q'][0]],
                        Ave_f01_Q2  = Anal_config.Charge_parity_data.f01_bar[Monitor_args['meas_q'][1]],
                        single_exp_time=20*1e-6)

#! Make sure the readout duration & integration time "same" for Q1 and Q2.

Raw_data_ch_mo_2Q, Process_data_ch_mo_2Q, id_ch_mo_2Q= Charge_parity_switching_monitor_2Q(Monitor_args,Ramsey_args_Q1,Ramsey_args_Q2,Charge_parity_args)




#%% Plot data: Charge_parity_switching_monitor_2Q -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
meas_q= list(Raw_data_ch_mo_2Q['Charge_parity'].keys())
P_rescale=False
result_combined= dict(Ramsey={},Charge_parity={})

for q in meas_q:
    if id_ch_mo_2Q != None:
        id_ch_mo_2Q_new= id_ch_mo_2Q+'_'+q
    else:
        id_ch_mo_2Q_new= None

    anal_info= dict(f01=Exper_config.XY_data.f01[q],
                    pi_01_Du=Exper_config.XY_data.pi_01_Du[q],
                    R_integration=Exper_config.Readout_data.R_integration[q], 
                    IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
                    IQ_e=Exper_config.Acquisition_data.IQ_e[q],  
                    IQ_f=Exper_config.Acquisition_data.IQ_f[q],  
                    IQ_d=Exper_config.Acquisition_data.IQ_d[q],
                    analysis_cloud_number=2,
                    Delta_f01_thres=0.005*1e6,
                    ) 
    plot_info= dict(linecut=0,
                    P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                    Realtime=False,total_exp_time=2.66) 

    result_ramsey_ch_mo_2Q= Analysis_engine().Ramsey(Raw_data_ch_mo_2Q['Ramsey'][q],Process_data_ch_mo_2Q['Ramsey'][q])
    result_cps_ch_mo_2Q= Analysis_engine().Charge_parity_switching(Process_data_ch_mo_2Q['Charge_parity'][q],anal_info)
    Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ch_mo_2Q['Ramsey'][q],Process_data_ch_mo_2Q['Ramsey'][q],result_ramsey_ch_mo_2Q, plot_info,Save_figure,Save_graph_path,id_ch_mo_2Q_new) 

    result_combined['Ramsey'][q]= result_ramsey_ch_mo_2Q
    result_combined['Charge_parity'][q]= result_cps_ch_mo_2Q

Visualize().Charge_parity_switching_2Q(meas_q,Raw_data_ch_mo_2Q['Charge_parity'],Process_data_ch_mo_2Q['Charge_parity'],result_combined['Charge_parity'],result_combined['Ramsey'], anal_info, plot_info,Save_figure,Save_graph_path,id_ch_mo_2Q)




#%% Photon_drive_charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

def Photon_drive_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args):
    save_time_info={}
    q= Monitor_args['q']
    New_fxy= Charge_parity_args['Ave_f01']
    scrambling_amp= Charge_parity_args['scrambling_amp']
    Stark_amp= Charge_parity_args['Stark_amp']
    single_exp_time=Charge_parity_args['single_exp_time']
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    ringdown=Charge_parity_args['ringdown']
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']

    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t2 = np.linspace(0,Ramsey_args['timeinterval']*Ramsey_args['timestep'],Ramsey_args['timestep']+1)
    #schedule setting
    sche_func_t2 = Ramsey_sche 
    sche_func_cp = Photon_Pi_odd_SS_sche
    sched_kwargs_t2 = dict(q=q,
                            New_fxy=New_fxy,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
    sched_kwargs_cp = dict(q=q,
                           Delay_time=0,#initial value
                           freeDu=0, #initial value
                            New_fxy=New_fxy,
                            ringdown=ringdown,
                            Stark_amp=Stark_amp,
                            scrambling_amp=scrambling_amp,
                            Exper_config_input=Exper_config,
                            )
    #mission setting
    mission_t2=dict(title="Ramsey_charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2['New_fxy'],
                                    detuning=0,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,),
                    )
    mission_cp=dict(title="Charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_cp,
                    schedule_func=sche_func_cp,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Charge_parity_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(shots=Charge_parity_args['shots'],
                                    ringdown=ringdown,
                                    scrambling_amp=scrambling_amp,
                                    Stark_amp=Stark_amp,
                                    f_xy='%E' %sched_kwargs_cp['New_fxy'],
                                    single_exp_time=single_exp_time,
                                    times=Monitor_args['times'],
                                    ),
                    )
    #Experiment execution 
    Raw_data_cp_collect,Raw_data_t2_collect=[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})

    dict_in = Save_format(paths, q, "Photon_drive_charge_parity_switching_monitor", save_time_info, hw_c, Exper_config, Anal_config, None)
    id = Init_Split_Exp(dict_in)

    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))
        Raw_data_t2= Measurement_Master(mission_t2)
        Raw_data_t2.Run(multiplexed=False,active_reset=Active_reset)
        Process_data_t2= Data_processing().Contrast_1Q(Raw_data_t2,Exper_config.Acquisition_data.IQ_g)
        result_ramsey= Analysis_engine().Ramsey(Raw_data_t2,Process_data_t2)
        #Use f01_bar as the pi_2 pulse frequency of Ramsey experiments
        Delta_f01= result_ramsey['Real_detune'][0]
        if Delta_f01==0:
            m=1
        else:
            m= round(round((1/(4*Delta_f01))*1e9)/4) # 4ns grid time resolution rounding
        free_Du= 4*m*1e-9
        Max_free_Du= single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-40*1e-9
        if free_Du<Max_free_Du:
            mission_cp['schedule_info']['freeDu']= free_Du
            mission_cp['schedule_info']['Delay_time']=  single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-free_Du
        else:
            mission_cp['schedule_info']['freeDu']= Max_free_Du
            mission_cp['schedule_info']['Delay_time']=  single_exp_time-2*(Exper_config.Readout_data.R_duration[q]+ringdown+Exper_config.XY_data.pi_01_Du[q])-Max_free_Du

        mission_cp['add_kwargs']['Min_Delta_f01']= 1/Max_free_Du/4
        Raw_data_cp= Measurement_Master(mission_cp)
        Raw_data_cp.Run(multiplexed=False,default_num_channels=2)

        if Monitor_args['Save'] is True:
            mission_t2_for_save = mission_Save(mission_t2)
            mission_cp_for_save = mission_Save(mission_cp)
            Save_Round_to_Mongo(dict_in, id, i, [Raw_data_t2.data_save[0],Raw_data_cp.data_save[0],mission_t2_for_save,mission_cp_for_save])
        else:

            Raw_data_t2_collect.append(Raw_data_t2.data_save[0])
            Raw_data_cp_collect.append(Raw_data_cp.data_save[0])
        
        #pulse_preview(Exper_config.device,sche_func_cp,mission_cp['schedule_info'])

    end_time = datetime.now()
    save_time_info.update({"Exp_end_time": end_time})

    if Monitor_args['Save']:
        Finish_Split_Exp(dict_in, id, end_time)
        
        _, _, Raw_data_groups = Retrieve_exp(id, dict_in['Database_file_path'])
        
        Raw_data_t2_collect = Raw_data_groups[0]
        Raw_data_cp_collect = Raw_data_groups[1]
        mission_t2_for_retr = Raw_data_groups[2]
        mission_cp_for_retr = Raw_data_groups[3]
        Save_data_t2 = Measurement_Save(mission_t2_for_retr[0], Raw_data_t2_collect)
        Save_data_cp = Measurement_Save(mission_cp_for_retr[0], Raw_data_cp_collect)

        title = 'Photon_drive_charge_parity_switching_monitor'
        Save_additional_args = Monitor_args['Save_additional_args'] + '_'
        Write_txt(Save_graph_path, q, Save_additional_args + title, id, start_time, end_time)
    else:
        id = None
        Save_data_t2 = Measurement_Save(mission_t2, Raw_data_t2_collect)
        Save_data_cp = Measurement_Save(mission_cp, Raw_data_cp_collect)



    Process_data_cp = Data_processing().Charge_parity_map_M1M2(Save_data_cp)
    Process_data_t2 = Data_processing().Contrast_1Q(Save_data_t2, Exper_config.Acquisition_data.IQ_g)
    
    Save_data_collect.update(dict(Charge_parity=Save_data_cp, Ramsey=Save_data_t2))
    Process_data_collect.update(dict(Charge_parity=Process_data_cp, Ramsey=Process_data_t2))

    Exper_config.get_All_info(q)

    return Save_data_collect, Process_data_collect, id

#q1   0.3*1e-6, 250, exp_time  20000*1e-6
#q2   0.8*1e-6, 250, exp_time  20000*1e-6
#q3   0.8*1e-6, 250, exp_time  20000*1e-6  

Monitor_args = dict(q='q2', 
                    times=20, 
                    Active_reset=True, #! Only for Ramsey
                    Active_reset_buffer_time=2*1e-6,
                    Save_additional_args="Stark_amp_0.08",
                    Save=True)    
Ramsey_args= dict(timeinterval  = 0.3*1e-6,
                 timestep      = 250,
                 n_avg         = 300)
Charge_parity_args = dict(ringdown   = 3*1e-6,
                          scrambling_amp= 0, #0, 0.1,0.15,0.2
                          Stark_amp= 0.08,
                          shots      = 10000, 
                          Ave_f01    = Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=20000*1e-6)


Raw_data_ph_ch_mo, Process_data_ph_ch_mo, id_ph_ch_mo= Photon_drive_charge_parity_switching_monitor(Monitor_args,Ramsey_args,Charge_parity_args)


#%% Plot data: Photon_drive_charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ph_ch_mo['Charge_parity'].meas_q

P_rescale=True

anal_info= dict(f01=Exper_config.XY_data.f01[q],
                pi_01_Du=Exper_config.XY_data.pi_01_Du[q],
                R_integration=Exper_config.Readout_data.R_integration[q], 
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
                IQ_e=Exper_config.Acquisition_data.IQ_e[q],  
                IQ_f=Exper_config.Acquisition_data.IQ_f[q],  
                IQ_d=Exper_config.Acquisition_data.IQ_d[q],
                analysis_cloud_number=2,
                precise_max_delta_f01=0.0286*1e6, #q1: 0.1065*1e6 q2: 0.0286*1e6  q3: 0.0335*1e6
                Delta_ng_thres=0.04,
                min_ng_thres=0,
                max_ng_thres=0.24,
                HMM_analysis_on=True,
                ) 
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=31/60) 

result_ramsey_ph_ch_mo= Analysis_engine().Ramsey(Raw_data_ph_ch_mo['Ramsey'],Process_data_ph_ch_mo['Ramsey'])
result_cps_ph_ch_mo= Analysis_engine().Charge_parity_switching(Process_data_ph_ch_mo['Charge_parity'],anal_info)
Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ph_ch_mo['Ramsey'],Process_data_ph_ch_mo['Ramsey'],result_ramsey_ph_ch_mo, plot_info,Save_figure,Save_graph_path,id_ph_ch_mo) 
Visualize().Charge_parity_switching(Raw_data_ph_ch_mo['Charge_parity'],Process_data_ph_ch_mo['Charge_parity'],result_cps_ph_ch_mo,result_ramsey_ph_ch_mo, anal_info, plot_info,Save_figure,Save_graph_path,id_ph_ch_mo)

# %%
