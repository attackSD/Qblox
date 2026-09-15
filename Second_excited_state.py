from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline


#%% f_state_Rabi -------------------------------------------------------------------------------------------------------------------------

def f_state_Rabi(XY_amp:float, XY_duration:float,n_avg:int=300,points:int=200,run:bool=True,XY_theta:str='X_theta',q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= f_Rabi_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_XY_amp= ManualParameter(name="XY_amp")
    samples = np.linspace(0,XY_amp,points) 
    sched_kwargs = dict(q=q,
                        XY_amp=Para_XY_amp,
                        XY_duration=XY_duration,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        Reset_cycle=Reset_cycle,
                        XY_theta='X_theta',
                        )
    if run:
        mission=dict(title="f_Rabi",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_XY_amp,
                        second_sweep=None,
                        first_samples=samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(XY_duration='%E' %XY_duration),
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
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
       sched_kwargs["XY_amp"]= sweep_para.reshape(sweep_para.shape or (1,))
       pulse_preview(Exper_config.device,sche_func,sched_kwargs)
       return None, None, None 
    

Raw_data_f_rabi, Process_data_f_rabi, id_f_rabi  =  f_state_Rabi(XY_amp      = 1,  # XY amplitude max
                                                                XY_duration = 240*1e-9, #fixed XY duration
                                                                n_avg       = 500,
                                                                points      = 101, # XY amplitude points
                                                                run         = True,
                                                                XY_theta    = 'X_theta', # X_theta or Y_theta 
                                                                q           = 'q0',
                                                                Save        = True,
                                                                Save_additional_args="PA_off") 

#%% Plot data: f_state_Rabi -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_f_rabi.meas_q
P_rescale=False
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))
   
result_f_rabi= Analysis_engine().Rabi(Raw_data_f_rabi,Process_data_f_rabi)
Visualize().f_Rabi(Raw_data_f_rabi,Process_data_f_rabi,result_f_rabi, plot_info,Save_figure,Save_graph_path,id_f_rabi) 

        
#%% Update pi_12_amplitude and pi_12_duration -------------------------------------------------------------------------------------------------------------------------

update= True
q= Raw_data_f_rabi.meas_q

if update:
    Update_XY_gate.pi_12_amp(Exper_config,q,value=result_f_rabi.attrs['pi_2'])
    Update_XY_gate.pi_12_Du(Exper_config,q,value=result_f_rabi.attrs['pi_Du'])  



#%%
def Three_states_single_shot(shots:int=1000,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Three_states_SS_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Raw_data_collect = {}
    Save_data_collect= {}
    def state_dep_sched(ini_state):
        sched_kwargs = dict(q=q,
                            ini_state=ini_state,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            Reset_cycle=Reset_cycle,
                            )
        if run:
            mission =  dict(title="Three_states_single_shot",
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
                            times=1,
                            add_kwargs=dict(ini_state=ini_state),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            Raw_data_collect[ini_state] = Raw_data
            Save_data_collect[ini_state] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})  
    state_dep_sched('g')
    state_dep_sched('e')
    state_dep_sched('f')
    Exper_config.get_All_info(q)
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if run:
        Process_data= Data_processing().Three_states_single_shot_1Q(Raw_data_collect)
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect['g'].title
            id= Save_to_Mongo(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data, id
    return None,None,None




Raw_data_collect_1Qss_t, Process_data_1Qss_t, id_1Qss_t= Three_states_single_shot(shots = 50000,
                                                                                run   = True,
                                                                                q     = 'q0',
                                                                                Save = True,
                                                                                Save_additional_args="PA_off")



#%%   Plot data: Three_states_single_shot -------------------------------------------------------------------------------------------------------------------------
 
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_collect_1Qss_t['g'].meas_q
anal_info=dict(T1=15*1e-6, tau= Exper_config.Readout_data.R_integration[q],
               Reset_time=Exper_config.Reset_time, 
                analysis_cloud_number=3,
               IQf_guess=[7*1e-3,-1.5*1e-3],
               IQd_guess=[12*1e-3,-3*1e-3],
               f01=Exper_config.XY_data.f01[q])
result_1Qss_t= Analysis_engine().Three_states_single_shot(Process_data_1Qss_t,anal_info)
Visualize().Three_states_single_shot(Raw_data_collect_1Qss_t,Process_data_1Qss_t,result_1Qss_t,anal_info,Save_figure,Save_graph_path,id_1Qss_t)



