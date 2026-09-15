from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%% Coherence_monitor_1Q -------------------------------------------------------------------------------------------------------------------------
def Coherence_monitor(Monitor_args,Thermal_args,T1_args,Ramsey_args):
    save_time_info={}
    q= Monitor_args['q']
    Reset_ini= Exper_config.Reset_time
    New_fxy= Exper_config.XY_data.f01[q]+Ramsey_args['detuning'] #Ramsey
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']
    #Reset time setting
    # if Active_reset:
    #     Reset_th= Exper_config.Readout_data.R_duration[q]+Exper_config.Readout_data.R_inte_delay[q]+Exper_config.XY_data.pi_01_Du[q]+2*Active_reset_buffer_time
    # else:
    Reset_th=Thermal_args['Reset_time']
    Reset_t1=T1_args['Reset_time']
    Reset_t2=Ramsey_args['Reset_time']
    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t1 = np.linspace(0,T1_args['timeinterval']*T1_args['timestep'],T1_args['timestep']+1)
    free_Du_samples_t2 = np.linspace(0,Ramsey_args['timeinterval']*Ramsey_args['timestep'],Ramsey_args['timestep']+1)
    #schedule setting
    sche_func_th = Qubit_SS_sche
    sche_func_t1 = T1_sche
    sche_func_t2 = Ramsey_sche 
    hw_c= Exper_config.device.hardware_config()
    sched_kwargs_th = dict(q=q,
                            ini_state='g',
                            Exper_config_input=Exper_config,
                            Active_reset=False,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            Reset_cycle=1,
                            )
    sched_kwargs_t1 = dict(q=q,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    sched_kwargs_t2 = dict(q=q,
                        New_fxy=New_fxy,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    #mission setting
    mission_th=dict(title="Thermal Population detection",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_th,
                    schedule_func=sche_func_th,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Thermal_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Monitor_times= Monitor_args['times'],
                                    shots=Thermal_args['shots'],
                                    Thermal_detect=True,
                                    Reset_time=Reset_th,
                                    Active_reset=False,
                                    Active_reset_buffer_time=Monitor_args['Active_reset_buffer_time'],
                                    ),
                    )
    mission_t1=dict(title="T1",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t1,
                    schedule_func=sche_func_t1,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=T1_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Monitor_times= Monitor_args['times'],
                                    Reset_time=Reset_t1,
                                    Active_reset=Monitor_args['Active_reset'],
                                    Active_reset_buffer_time=Monitor_args['Active_reset_buffer_time'],
                                    ),
                    )
    mission_t2=dict(title="Ramsey",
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
                    add_kwargs=dict(Monitor_times= Monitor_args['times'],
                                    f_xy='%E' %sched_kwargs_t2['New_fxy'],
                                    detuning=Ramsey_args['detuning'],
                                    Reset_time=Reset_t2,
                                    Active_reset=Monitor_args['Active_reset'],
                                    Active_reset_buffer_time=Monitor_args['Active_reset_buffer_time'],
                                    ),
                    )
    #Experiment execution 
    Raw_data_th_collect,Raw_data_t1_collect,Raw_data_t2_collect=[],[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})
    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))

        Update_Reset_time.Reset(Exper_config,Reset_th)
        Raw_data_th= Measurement_Master(mission_th)
        Raw_data_th.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_th_collect.append(Raw_data_th.data_save[0]) 

        Update_Reset_time.Reset(Exper_config,Reset_t1)
        Raw_data_t1= Measurement_Master(mission_t1)
        Raw_data_t1.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t1_collect.append(Raw_data_t1.data_save[0]) 

        Update_Reset_time.Reset(Exper_config,Reset_t2)
        Raw_data_t2= Measurement_Master(mission_t2)
        Raw_data_t2.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t2_collect.append(Raw_data_t2.data_save[0])

    Save_data_th= Measurement_Save(mission_th,Raw_data_th_collect)
    Save_data_t1= Measurement_Save(mission_t1,Raw_data_t1_collect)
    Save_data_t2= Measurement_Save(mission_t2,Raw_data_t2_collect)
    Process_data_th= Data_processing().Single_shot_1Q(Save_data_th)
    Process_data_t1= Data_processing().Contrast_1Q(Save_data_t1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2= Data_processing().Contrast_1Q(Save_data_t2,Exper_config.Acquisition_data.IQ_g)
    Save_data_collect.update(dict(Thermal=Save_data_th,
                                  T1=Save_data_t1,
                                  Ramsey=Save_data_t2))
    Process_data_collect.update(dict(Thermal=Process_data_th,
                                    T1=Process_data_t1,
                                    Ramsey=Process_data_t2))
    Exper_config.get_All_info(q)
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    Update_Reset_time.Reset(Exper_config,Reset_ini)
    if Monitor_args['Save'] is True:
        title='Coherence monitor'
        Save_additional_args= Monitor_args['Save_additional_args']
        Save_additional_args+='_'
        id= Save_to_Mongo_in_chunk(Save_format(paths,q,Save_additional_args+title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
        Write_txt(Save_graph_path,q,Save_additional_args+title,id,start_time,end_time)
    else: 
        id=None
    return Save_data_collect, Process_data_collect, id

#! if Active_reset is True, the program ignores the Reset_time in args of T1 and Ramsey.
Monitor_args = dict(q='q2',
                    times=3,
                    Active_reset=False,
                    Active_reset_buffer_time=3*1e-6,
                    Save_additional_args="PA_off",
                    Save=True)    
Thermal_args = dict(shots = 20000, #! Without using the active reset
                    Reset_time = Exper_config.Reset_time)
T1_args = dict(timeinterval = 5*1e-6,
               timestep     = 60,
               n_avg        = 100,
               Reset_time   = Exper_config.Reset_time)
Ramsey_args=dict(detuning     = 0.3e6,
                timeinterval  = 0.1*1e-6,
                timestep      = 150,
                n_avg         = 100,
                Reset_time   = Exper_config.Reset_time)

Raw_data_coh_mo, Process_data_coh_mo, id_coh_mo= Coherence_monitor(Monitor_args,Thermal_args,T1_args,Ramsey_args)


#%% Plot data: Coherence_monitor_1Q -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_coh_mo['Thermal'].meas_q

P_rescale=False

plot_info= dict(linecut=251,
                f01=Exper_config.XY_data.f01[q],
                Reset_time=Raw_data_coh_mo['Thermal'].add_kwargs['Reset_time'], #! Only use in thermal detect
                R_integration=Exper_config.Readout_data.R_integration[q], #! Only use in thermal detect
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],   #! Only use in thermal detect
                IQ_e=Exper_config.Acquisition_data.IQ_e[q],   #! Only use in thermal detect
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=5+26/60) 
fit_info=dict(IeQe_guess=Exper_config.Acquisition_data.IQ_e[q]) #! Only use in thermal detect

# result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data_coh_mo['Thermal'],Process_data_coh_mo['Thermal'],fit_info)
# result_t1= Analysis_engine().T1(Raw_data_coh_mo['T1'],Process_data_coh_mo['T1'])
# result_ramsey= Analysis_engine().Ramsey(Raw_data_coh_mo['Ramsey'],Process_data_coh_mo['Ramsey'])

T1_s= Visualize().Single_shot_ref_check(Raw_data_coh_mo['Thermal'],Process_data_coh_mo['Thermal'],result_ssrc, plot_info,Save_figure,Save_graph_path,id_coh_mo)
Visualize().T1(Raw_data_coh_mo['T1'], Process_data_coh_mo['T1'],result_t1,plot_info,Save_figure,Save_graph_path,id_coh_mo)
Visualize().Ramsey(Raw_data_coh_mo['Ramsey'],Process_data_coh_mo['Ramsey'],result_ramsey, plot_info,Save_figure,Save_graph_path,id_coh_mo) 

result_combined= dict(Thermal=result_ssrc,
                        T1=result_t1,
                        Ramsey=result_ramsey,
                        T1_s=T1_s)
Visualize().Coherence_monitor(result_combined, plot_info,Save_figure,Save_graph_path,id_coh_mo)



#%% Coherence_monitor_2Q -------------------------------------------------------------------------------------------------------------------------
def Coherence_monitor_2Q(Monitor_args,Thermal_args,T1_args,Ramsey_args):
    save_time_info={}
    meas_q= Monitor_args['meas_q']
    Reset_ini= Exper_config.Reset_time
    New_fxy_1= Exper_config.XY_data.f01[meas_q[0]]+Ramsey_args['detuning'] #Ramsey
    New_fxy_2= Exper_config.XY_data.f01[meas_q[1]]+Ramsey_args['detuning'] #Ramsey
    LO1= Exper_config.XY_data.f01[meas_q[0]]+Exper_config.XY_data.IF[meas_q[0]]
    LO2= Exper_config.XY_data.f01[meas_q[1]]+Exper_config.XY_data.IF[meas_q[1]]
    hw_c_1= set_LO_frequency(Exper_config.device,q=meas_q[0],type='xy',LO_frequency=LO1)
    hw_c_2= set_LO_frequency(Exper_config.device,q=meas_q[1],type='xy',LO_frequency=LO2)
    Readout_voltage_overflow_shielder(Exper_config,meas_q)
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']
    #Reset time setting
    if Active_reset:
        Reset_th= Exper_config.Readout_data.R_duration[meas_q[0]]+Exper_config.Readout_data.R_inte_delay[meas_q[0]]+Exper_config.XY_data.pi_01_Du[meas_q[0]]+TRIGGER_DELAY+2*Active_reset_buffer_time
    else:
         Reset_th=Thermal_args['Reset_time']
    Reset_t1=T1_args['Reset_time']
    Reset_t2=Ramsey_args['Reset_time']
    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t1 = np.linspace(0,T1_args['timeinterval']*T1_args['timestep'],T1_args['timestep']+1)
    free_Du_samples_t2 = np.linspace(0,Ramsey_args['timeinterval']*Ramsey_args['timestep'],Ramsey_args['timestep']+1)
    #schedule setting
    sche_func_th = Multi_2Q_SS_sche
    sche_func_t1 = T1_sche
    sche_func_t2 = Ramsey_sche 
    hw_c= Exper_config.device.hardware_config()
    sched_kwargs_th =  dict(q=meas_q,
                            ini_state=['g','g'],
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_t1_1 =dict(q=meas_q[0],
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_t2_1 =dict(q=meas_q[0],
                            New_fxy=New_fxy_1,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_t1_2 = dict(q=meas_q[1],
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_t2_2 = dict(q=meas_q[1],
                            New_fxy=New_fxy_2,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    #mission setting
    mission_th=dict(title="Thermal Population detection",
                    meas_q=str(meas_q),
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=None,
                    schedule_info=sched_kwargs_th,
                    schedule_func=sche_func_th,
                    first_sweep=None,
                    second_sweep=None,
                    first_samples=None,
                    second_samples=None,
                    single_shot=True,
                    n_avg_or_shots=Thermal_args['shots'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(shots=Thermal_args['shots'],
                                    Thermal_detect=True,
                                    Reset_time=Reset_th,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
    mission_t1_1=dict(title="T1",
                    meas_q=meas_q[0],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t1_1,
                    schedule_func=sche_func_t1,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=T1_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Reset_time=Reset_t1,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
    mission_t1_2=dict(title="T1",
                    meas_q=meas_q[1],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t1_2,
                    schedule_func=sche_func_t1,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=T1_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Reset_time=Reset_t1,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
    mission_t2_1=dict(title="Ramsey",
                    meas_q=meas_q[0],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_1,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_1['New_fxy'],
                                    detuning=Ramsey_args['detuning'],
                                    Reset_time=Reset_t2,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
    mission_t2_2=dict(title="Ramsey",
                    meas_q=meas_q[1],
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_2['New_fxy'],
                                    detuning=Ramsey_args['detuning'],
                                    Reset_time=Reset_t2,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
                    )
    #Experiment execution 
    Raw_data_th_collect_1,Raw_data_th_collect_2,Raw_data_t1_collect_1,Raw_data_t2_collect_1,Raw_data_t1_collect_2,Raw_data_t2_collect_2=[],[],[],[],[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})
    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))

        Update_Reset_time.Reset(Exper_config,Reset_th)
        Raw_data_th= Measurement_Master(mission_th)
        Raw_data_th.Run(multiplexed=True,active_reset=Active_reset)
        Raw_data_th_collect_1.append(Raw_data_th.data_save[0][:2])
        Raw_data_th_collect_2.append(Raw_data_th.data_save[0][2:])

        Update_Reset_time.Reset(Exper_config,Reset_t1)
        Raw_data_t1_1= Measurement_Master(mission_t1_1)
        Raw_data_t1_1.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t1_collect_1.append(Raw_data_t1_1.data_save[0]) 

        Update_Reset_time.Reset(Exper_config,Reset_t1)
        Raw_data_t1_2= Measurement_Master(mission_t1_2)
        Raw_data_t1_2.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t1_collect_2.append(Raw_data_t1_2.data_save[0]) 
   
        Update_Reset_time.Reset(Exper_config,Reset_t2)
        Raw_data_t2_1= Measurement_Master(mission_t2_1)
        Raw_data_t2_1.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t2_collect_1.append(Raw_data_t2_1.data_save[0])

        Update_Reset_time.Reset(Exper_config,Reset_t2)
        Raw_data_t2_2= Measurement_Master(mission_t2_2)
        Raw_data_t2_2.Run(multiplexed=False,active_reset=Active_reset)
        Raw_data_t2_collect_2.append(Raw_data_t2_2.data_save[0])
        
    Save_data_th_1= Measurement_Save(mission_th,Raw_data_th_collect_1)
    Save_data_th_2= Measurement_Save(mission_th,Raw_data_th_collect_2)
    Save_data_t1_1= Measurement_Save(mission_t1_1,Raw_data_t1_collect_1)
    Save_data_t2_1= Measurement_Save(mission_t2_1,Raw_data_t2_collect_1)
    Save_data_t1_2= Measurement_Save(mission_t1_2,Raw_data_t1_collect_2)
    Save_data_t2_2= Measurement_Save(mission_t2_2,Raw_data_t2_collect_2)
    Process_data_th_1= Data_processing().Single_shot_2Q(Save_data_th_1)
    Process_data_th_2= Data_processing().Single_shot_2Q(Save_data_th_2)
    Process_data_t1_1= Data_processing().Contrast_1Q(Save_data_t1_1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2_1= Data_processing().Contrast_1Q(Save_data_t2_1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t1_2= Data_processing().Contrast_1Q(Save_data_t1_2,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2_2= Data_processing().Contrast_1Q(Save_data_t2_2,Exper_config.Acquisition_data.IQ_g)
    Save_data_collect.update(dict(Thermal={meas_q[0]:Save_data_th_1,meas_q[1]:Save_data_th_2},
                                  T1={meas_q[0]:Save_data_t1_1,meas_q[1]:Save_data_t1_2},
                                  Ramsey={meas_q[0]:Save_data_t2_1,meas_q[1]:Save_data_t2_2}))
    Process_data_collect.update(dict(Thermal={meas_q[0]:Process_data_th_1,meas_q[1]:Process_data_th_2},
                                    T1={meas_q[0]:Process_data_t1_1,meas_q[1]:Process_data_t1_2},
                                    Ramsey={meas_q[0]:Process_data_t2_1,meas_q[1]:Process_data_t2_2}))
    Exper_config.get_All_info(meas_q[0])
    Exper_config.get_All_info(meas_q[1])
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    Update_Reset_time.Reset(Exper_config,Reset_ini)
    if Monitor_args['Save'] is True:
        title='Coherence monitor 2Q'
        Save_additional_args= Monitor_args['Save_additional_args']
        Save_additional_args+='_'
        id= Save_to_Mongo_in_chunk(Save_format(paths,meas_q[0]+meas_q[1],Save_additional_args+title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
        Write_txt(Save_graph_path,meas_q[0]+meas_q[1],Save_additional_args+title,id,start_time,end_time)
    else: 
        id=None
    return Save_data_collect, Process_data_collect, id


#! if Active_reset is True, the program ignores all the Reset_time in args.

Monitor_args = dict(meas_q=['q2','q3'],
                    times=1,
                    Active_reset=True,
                    Active_reset_buffer_time=3*1e-6,
                    Save_additional_args="PA_off",
                    Save=False)    
Thermal_args = dict(shots = 10000,
                    Reset_time = 2*1e-6)
T1_args = dict(timeinterval = 10*1e-6,
               timestep     = 50,
               n_avg        = 200,
               Reset_time   = 500*1e-6)
Ramsey_args=dict(detuning     = 0.1e6,
                timeinterval  = 0.5*1e-6,
                timestep      = 60,
                n_avg         = 200,
                Reset_time   = 500*1e-6)

Raw_data_coh_mo_2Q, Process_data_coh_mo_2Q, id_coh_mo_2Q= Coherence_monitor_2Q(Monitor_args,Thermal_args,T1_args,Ramsey_args)


#%% Plot data: Coherence_monitor_2Q -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
meas_q= list(Raw_data_coh_mo_2Q['Thermal'].keys())
P_rescale=False

result_combined={}
for q in meas_q:
    if id_coh_mo_2Q != None:
        id_coh_mo_2Q_new= id_coh_mo_2Q+'_'+q
    else:
        id_coh_mo_2Q_new= None

    plot_info= dict(linecut=1,
                    f01=Exper_config.XY_data.f01[q],
                    Reset_time=Raw_data_coh_mo_2Q['Thermal'][q].add_kwargs['Reset_time'], #! Only use in thermal detect
                    R_integration=Exper_config.Readout_data.R_integration[q], #! Only use in thermal detect
                    IQ_g=Exper_config.Acquisition_data.IQ_g[q],   #! Only use in thermal detect
                    IQ_e=Exper_config.Acquisition_data.IQ_e[q],   #! Only use in thermal detect
                    P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                    Realtime=False,total_exp_time=35/60) 
    fit_info=dict(IeQe_guess=Exper_config.Acquisition_data.IQ_e[q]) #! Only use in thermal detect

    result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data_coh_mo_2Q['Thermal'][q],Process_data_coh_mo_2Q['Thermal'][q],fit_info)
    result_t1= Analysis_engine().T1(Raw_data_coh_mo_2Q['T1'][q],Process_data_coh_mo_2Q['T1'][q])
    result_ramsey= Analysis_engine().Ramsey(Raw_data_coh_mo_2Q['Ramsey'][q],Process_data_coh_mo_2Q['Ramsey'][q])
    
    T1_s= Visualize().Single_shot_ref_check(Raw_data_coh_mo_2Q['Thermal'][q],Process_data_coh_mo_2Q['Thermal'][q],result_ssrc, plot_info,Save_figure,Save_graph_path,id_coh_mo_2Q_new)
    Visualize().T1(Raw_data_coh_mo_2Q['T1'][q], Process_data_coh_mo_2Q['T1'][q],result_t1,plot_info,Save_figure,Save_graph_path,id_coh_mo_2Q_new)
    Visualize().Ramsey(Raw_data_coh_mo_2Q['Ramsey'][q],Process_data_coh_mo_2Q['Ramsey'][q],result_ramsey, plot_info,Save_figure,Save_graph_path,id_coh_mo_2Q_new) 

    result_combined[q]= dict(Thermal=result_ssrc,
                                T1=result_t1,
                                Ramsey=result_ramsey,
                                T1_s=T1_s)
    Visualize().Coherence_monitor(result_combined[q], plot_info,Save_figure,Save_graph_path,id_coh_mo_2Q_new)

#%%
plot_info_2Q= dict(f01=Exper_config.XY_data.f01, #! Fill the full pack of f01
                    Realtime=False,total_exp_time=4)
Visualize().Coherence_monitor_2Q(result_combined, plot_info_2Q,Save_figure,Save_graph_path,id_coh_mo_2Q)






#%% Coherence_monitor_parity_1Q -------------------------------------------------------------------------------------------------------------------------
def Coherence_monitor_parity(Monitor_args,T1_args,Ramsey_args,Charge_parity_args):
    save_time_info={}
    q= Monitor_args['q']
    New_fxy_1= Charge_parity_args['Ave_f01']
    New_fxy_2= Charge_parity_args['Ave_f01']+Ramsey_args['detuning']
    scrambling_amp= Charge_parity_args['scrambling_amp']
    single_exp_time= Charge_parity_args['single_exp_time']
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    ringdown=Charge_parity_args['ringdown']
    Active_reset= Monitor_args['Active_reset']
    Active_reset_buffer_time= Monitor_args['Active_reset_buffer_time']

    #Sweep parameters setting
    Para_free_Du = ManualParameter(name="free_Duration")
    free_Du_samples_t1 = np.linspace(0,T1_args['timeinterval']*T1_args['timestep'],T1_args['timestep']+1)
    free_Du_samples_t2_1 = np.linspace(0,Ramsey_args['timeinterval_1']*Ramsey_args['timestep_1'],Ramsey_args['timestep_1']+1)
    free_Du_samples_t2_2 = np.linspace(0,Ramsey_args['timeinterval_2']*Ramsey_args['timestep_2'],Ramsey_args['timestep_2']+1)
    #schedule setting
    sche_func_t1 = T1_sche
    sche_func_t2 = Ramsey_sche 
    sche_func_cp = Pi_odd_SS_sche
    sched_kwargs_t1 = dict(q=q,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    sched_kwargs_t2_1 = dict(q=q,
                            New_fxy=New_fxy_1,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_t2_2 = dict(q=q,
                            New_fxy=New_fxy_2,
                            freeduration=Para_free_Du,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    sched_kwargs_cp = dict(q=q,
                            Delay_time=0,#initial value
                            freeDu=0, #initial value
                            New_fxy=New_fxy_1,
                            ringdown=ringdown,
                            scrambling_amp=scrambling_amp,
                            Exper_config_input=Exper_config,
                            )
    
    #mission setting

    mission_t1=dict(title="T1",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t1,
                    schedule_func=sche_func_t1,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=T1_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Monitor_times= Monitor_args['times'],
                                    Active_reset=Monitor_args['Active_reset'],
                                    Active_reset_buffer_time=Monitor_args['Active_reset_buffer_time'],
                                    ),
                    )
    mission_t2_1=dict(title="Ramsey_charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_1,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2_1,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_1['New_fxy'],
                                    detuning=0,
                                    Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,),
                    )
    mission_t2_2=dict(title="Ramsey_charge_parity",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=1,
                    schedule_info=sched_kwargs_t2_2,
                    schedule_func=sche_func_t2,
                    first_sweep=Para_free_Du,
                    second_sweep=None,
                    first_samples=free_Du_samples_t2_2,
                    second_samples=None,
                    single_shot=False,
                    n_avg_or_shots=Ramsey_args['n_avg'],
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(f_xy='%E' %sched_kwargs_t2_2['New_fxy'],
                                    detuning=Ramsey_args['detuning'],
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
    Raw_data_t1_collect,Raw_data_t2_1_collect,Raw_data_t2_2_collect,Raw_data_cp_collect=[],[],[],[]
    Process_data_collect,Save_data_collect={},{}
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})

    dict_in = Save_format(paths, q, "Coherence_monitor_parity", save_time_info, hw_c, Exper_config, Anal_config, None)
    id = Init_Split_Exp(dict_in)

    for i in range(Monitor_args['times']):
        print("\033[35m Monitor loop %.0f times \033[0m" %(i+1))
        #! T1  
        Raw_data_t1= Measurement_Master(mission_t1)
        Raw_data_t1.Run(multiplexed=False,active_reset=Active_reset)

        #! Ramsey
        Raw_data_t2_1= Measurement_Master(mission_t2_1)
        Raw_data_t2_1.Run(multiplexed=False,active_reset=Active_reset)
        Process_data_t2_1= Data_processing().Contrast_1Q(Raw_data_t2_1,Exper_config.Acquisition_data.IQ_g)
        result_ramsey= Analysis_engine().Ramsey(Raw_data_t2_1,Process_data_t2_1)

        #Use f01_bar as the pi_2 pulse frequency of Ramsey experiments
        Delta_f01= result_ramsey['Real_detune'][0]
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

        Raw_data_t2_2= Measurement_Master(mission_t2_2)
        Raw_data_t2_2.Run(multiplexed=False,active_reset=Active_reset)

        if Monitor_args['Save'] is True:
            mission_t1_for_save = mission_Save(mission_t1)
            mission_t2_1_for_save = mission_Save(mission_t2_1)
            mission_t2_2_for_save = mission_Save(mission_t2_2)
            mission_cp_for_save = mission_Save(mission_cp)
            Save_Round_to_Mongo(dict_in, id, i, [Raw_data_t1.data_save[0],
                                                 Raw_data_t2_1.data_save[0],
                                                 Raw_data_t2_2.data_save[0],
                                                 Raw_data_cp.data_save[0],
                                                 mission_t1_for_save,
                                                 mission_t2_1_for_save,
                                                 mission_t2_2_for_save,
                                                 mission_cp_for_save])
        else:
            Raw_data_t1_collect.append(Raw_data_t1.data_save[0])
            Raw_data_t2_1_collect.append(Raw_data_t2_1.data_save[0]) 
            Raw_data_t2_2_collect.append(Raw_data_t2_2.data_save[0])
            Raw_data_cp_collect.append(Raw_data_cp.data_save[0])

    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if Monitor_args['Save']:
        Finish_Split_Exp(dict_in, id, end_time)
        
        _, _, Raw_data_groups = Retrieve_exp(id, dict_in['Database_file_path'])

        Raw_data_t1_collect = Raw_data_groups[0]
        Raw_data_t2_1_collect = Raw_data_groups[1]
        Raw_data_t2_2_collect = Raw_data_groups[2]
        Raw_data_cp_collect = Raw_data_groups[3]
        mission_t1_for_retr = Raw_data_groups[4]
        mission_t2_1_for_retr = Raw_data_groups[5]
        mission_t2_2_for_retr = Raw_data_groups[6]
        mission_cp_for_retr = Raw_data_groups[7]

        Save_data_t1= Measurement_Save(mission_t1_for_retr[0],Raw_data_t1_collect)
        Save_data_t2_1= Measurement_Save(mission_t2_1_for_retr[0],Raw_data_t2_1_collect)
        Save_data_t2_2= Measurement_Save(mission_t2_2_for_retr[0],Raw_data_t2_2_collect)
        Save_data_cp= Measurement_Save(mission_cp_for_retr[0],Raw_data_cp_collect)

        title = 'Coherence_monitor_parity'
        Save_additional_args = Monitor_args['Save_additional_args'] + '_'
        Write_txt(Save_graph_path, q, Save_additional_args + title, id, start_time, end_time)
    else:
        id = None
        Save_data_t1= Measurement_Save(mission_t1,Raw_data_t1_collect)
        Save_data_t2_1= Measurement_Save(mission_t2_1,Raw_data_t2_1_collect)
        Save_data_t2_2= Measurement_Save(mission_t2_2,Raw_data_t2_2_collect)
        Save_data_cp= Measurement_Save(mission_cp,Raw_data_cp_collect)


    Process_data_t1= Data_processing().Contrast_1Q(Save_data_t1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2_1= Data_processing().Contrast_1Q(Save_data_t2_1,Exper_config.Acquisition_data.IQ_g)
    Process_data_t2_2= Data_processing().Contrast_1Q(Save_data_t2_2,Exper_config.Acquisition_data.IQ_g)
    Process_data_cp= Data_processing().Charge_parity_map_M1M2(Save_data_cp)


    Save_data_collect.update(dict(T1=Save_data_t1,
                                  Ramsey1=Save_data_t2_1,
                                  Ramsey2=Save_data_t2_2,
                                  Charge_parity=Save_data_cp))
    Process_data_collect.update(dict(T1=Process_data_t1,
                                    Ramsey1=Process_data_t2_1,
                                    Ramsey2=Process_data_t2_2,
                                    Charge_parity=Process_data_cp))
    
    Exper_config.get_All_info(q)

    return Save_data_collect, Process_data_collect, id


#! if Active_reset is True, the program ignores the Reset_time in args of T1 and Ramsey.
Monitor_args = dict(q='q2',
                    times=1,
                    Active_reset=True,
                    Active_reset_buffer_time=2*1e-6,
                    Save_additional_args="Tb_45.9mK",
                    Save=False)    

T1_args = dict(timeinterval = 30*1e-6,
               timestep     = 50,
               n_avg         = 150)


Ramsey_args= dict(detuning=0.15*1e6, #q1: 0.3*1e-6 q2:0.15*1e-6
                timeinterval_1  = 0.4*1e-6, #q1: 0.2*1e-6 q2:0.4*1e-6
                timestep_1      = 300,
                timeinterval_2  = 0.3*1e-6, #q1: 0.1*1e-6 q2:0.3*1e-6
                timestep_2      = 250,
                n_avg         = 300)

Charge_parity_args = dict(ringdown   = 2*1e-6,
                          scrambling_amp= 0, 
                          shots      = 10000, 
                          Ave_f01    = Anal_config.Charge_parity_data.f01_bar[Monitor_args['q']],
                          single_exp_time=1000*1e-6)



Raw_data_coh_mo_p, Process_data_coh_mo_p, id_coh_mo_p= Coherence_monitor_parity(Monitor_args,T1_args,Ramsey_args,Charge_parity_args)


#%% Plot data: Coherence_monitor_parity -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_coh_mo_p['T1'].meas_q

P_rescale=True

anal_info= dict(f01=Exper_config.XY_data.f01[q],
                pi_01_Du=Exper_config.XY_data.pi_01_Du[q],
                IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
                IQ_e=Exper_config.Acquisition_data.IQ_e[q], 
                precise_max_delta_f01=0.0286*1e6,  #q1: 0.1065*1e6 q2: 0.0286*1e6  q3: 0.0335*1e6
                Delta_ng_thres=0.02, 
                min_ng_thres=0,
                max_ng_thres=0.25,
                f01_bar= Anal_config.Charge_parity_data.f01_bar[q],
                analysis_cloud_number=2,
                ng_precise_normalize=True,
                HMM_analysis_on=True,
                linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=True,total_exp_time=3.5
                ) 

result_t1_coh_mo_p= Analysis_engine().T1(Raw_data_coh_mo_p['T1'],Process_data_coh_mo_p['T1'])
result_ramsey1_coh_mo_p= Analysis_engine().Ramsey(Raw_data_coh_mo_p['Ramsey1'],Process_data_coh_mo_p['Ramsey1'])
result_ramsey2_coh_mo_p= Analysis_engine().Ramsey_charge_parity(Raw_data_coh_mo_p['Ramsey2'],Process_data_coh_mo_p['Ramsey2'])
result_cps_coh_mo_p= Analysis_engine().Charge_parity_switching(Process_data_coh_mo_p['Charge_parity'],anal_info)
Visualize().T1(Raw_data_coh_mo_p['T1'], Process_data_coh_mo_p['T1'],result_t1_coh_mo_p,anal_info,Save_figure,Save_graph_path,id_coh_mo_p)
Visualize().Ramsey(Raw_data_coh_mo_p['Ramsey1'],Process_data_coh_mo_p['Ramsey1'],result_ramsey1_coh_mo_p, anal_info,Save_figure,Save_graph_path,id_coh_mo_p) 
Visualize().Ramsey_charge_parity(Raw_data_coh_mo_p['Ramsey2'],Process_data_coh_mo_p['Ramsey2'],result_ramsey2_coh_mo_p, anal_info,Save_figure,Save_graph_path,id_coh_mo_p) 
Visualize().Coherence_monitor_parity(Raw_data_coh_mo_p['Charge_parity'],Process_data_coh_mo_p['Charge_parity'],result_t1_coh_mo_p,result_cps_coh_mo_p,result_ramsey1_coh_mo_p,result_ramsey2_coh_mo_p, anal_info,Save_figure,Save_graph_path,id_coh_mo_p)



# %%
