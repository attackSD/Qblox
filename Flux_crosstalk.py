from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline


#%% Flux_crosstalk_two_tone -------------------------------------------------------------------------------------------------------------------------
def Flux_crosstalk_two_tone(Z_source_q_amp_start:float,Z_source_q_amp_end:float,Z_detect_q_amp_start:float,Z_detect_q_amp_end:float,New_fxy:float,xyamp:float=0.02,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,Z_target_points:int=201,Z_meas_points:int=200,run:bool=True,source_q:str='q0',detect_q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Flux_crosstalk_two_tone_sche
    LO= New_fxy+Exper_config.XY_data.IF[detect_q]
    hw_c= set_LO_frequency(Exper_config.device,q=detect_q,type='xy',LO_frequency=LO)
    Z_t = ManualParameter(name="Z_source_q_amp")
    Z_q = ManualParameter(name="Z_detect_q_amp")
    Z_source_q_samples = np.linspace(Z_source_q_amp_start,Z_source_q_amp_end,Z_target_points)
    Z_detect_q_samples = np.linspace(Z_detect_q_amp_start,Z_detect_q_amp_end,Z_meas_points)
    sched_kwargs =dict(source_q=source_q,
                        detect_q=detect_q,
                        Z_source_q_amp=Z_t,
                        Z_detect_q_amp=Z_q,
                        New_fxy=New_fxy,
                        spec_amp = xyamp,
                        spec_Du  = 10e-6,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission =  dict(title="Flux_crosstalk_two_tone",
                        meas_q=detect_q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Z_t,
                        second_sweep=Z_q,
                        first_samples=Z_source_q_samples,
                        second_samples=Z_detect_q_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(f_xy='%E' %sched_kwargs['New_fxy'],
                                        source_q=source_q,
                                        detect_q=detect_q,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,),
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(detect_q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,detect_q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,detect_q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para1= np.array(Z_source_q_samples[:n_s])
        sweep_para2= np.array(Z_detect_q_samples[:2])
        sched_kwargs['Z_source_q_amp']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['Z_detect_q_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None



Raw_data_fct,Process_data_fct, id_fct = Flux_crosstalk_two_tone(Z_source_q_amp_start= 0.4,
                                                                Z_source_q_amp_end   = 0.5,
                                                                Z_detect_q_amp_start= -0.03,
                                                                Z_detect_q_amp_end   = -0.02,
                                                                New_fxy= 4.13*1e9,
                                                                xyamp=0.05,
                                                                Active_reset = False,
                                                                Active_reset_buffer_time = 2*1e-6,
                                                                n_avg= 100,
                                                                Z_target_points = 41,
                                                                Z_meas_points=41,
                                                                run  = True,
                                                                source_q='q1', #! source_q != detect_q
                                                                detect_q ='q0', #! source_q != detect_q
                                                                Save = True,
                                                                Save_additional_args="PA_off")



#%%  Plot data: Flux_crosstalk_two_tone -------------------------------------------------------------------------------------------------------------------------
Save_figure=True # Without save the data, you can't save the graph
P_rescale=False
q= Raw_data_fct.meas_q
fit_info=dict(fit_window_data_index = [20,-1])
plot_info= dict(P_rescale=P_rescale,
                Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                linecut=0, 
                readout_qubit_info=True,
                color_bound=False,
                bound_value=[0,1])
  

result_fct= Analysis_engine().Flux_crosstalk_two_tone(Raw_data_fct,Process_data_fct,fit_info)
flux_crosstalk_info= Visualize().Flux_crosstalk_two_tone(Raw_data_fct,Process_data_fct,result_fct,plot_info,Save_figure,Save_graph_path,id_fct) 

#%% Update flux_crosstalk_info here -------------------------------------------------------------------------------------------------------------------------

update = True
source_q= Raw_data_fct.add_kwargs['source_q']  #! source_q != detect_q
detect_q= Raw_data_fct.add_kwargs['detect_q']
if update:
    Update_Flux_crosstalk_analysis.matrix(Anal_config,source_q,detect_q,-flux_crosstalk_info)


#%% Virtual_Z_Ramsey -------------------------------------------------------------------------------------------------------------------------

def Virtual_Z_Ramsey(Z_amp_detect:float,Z_amp_source:float,timeinterval:float,timestep:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,run:bool=True,source_q:str='q0',detect_q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[detect_q] + Exper_config.XY_data.IF[detect_q]
    hw_c= set_LO_frequency(Exper_config.device,q=detect_q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    samples = np.linspace(0,timeinterval*timestep,timestep+1)
    sche_func= Virtual_Z_Ramsey_sche
    Z_idle={source_q:[Z_amp_source,True]}
    Compensated_Z_dict= Flux_Z_gate_compensation(detect_q,np.array([Z_amp_detect]),Z_idle,Anal_config,True)
    print(Compensated_Z_dict)
    f01_spec= Anal_config.Zq_gate_data.Z_vs_f01_conversion[detect_q]
    Ec         = f01_spec['Ec']
    Ejmax      = f01_spec['Ejmax']   
    m_fit      = f01_spec['m']
    phi_offset = f01_spec['phi_offset']
    d_fit      = f01_spec['d']
    #! self-correction for idle point qubit frequency (from ohter calibration) with the one from spectum function
    idle_f01= Transmon(0,m_fit,Ejmax,Ec,phi_offset,d_fit)
    Trans_Z= Transmon(Z_amp_detect,m_fit,Ejmax,Ec,phi_offset,d_fit)
    difference= idle_f01-Exper_config.XY_data.f01[detect_q]
    virtual_detuning= (Trans_Z-difference)-Exper_config.XY_data.f01[detect_q]
    if Z_amp_detect>=0:
        pass
    else:
        virtual_detuning=-virtual_detuning
    sched_kwargs = dict(detect_q=detect_q,
                        freeduration=Para_free_Du,
                        Z_amp=Compensated_Z_dict[detect_q],
                        virtual_detuning= virtual_detuning,
                        Exper_config_input=Exper_config,
                        Compensated_Z_dict=Compensated_Z_dict,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="Virtual_Z_Ramsey",
                        meas_q=detect_q,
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
                        times=1,
                        add_kwargs=dict(Z_amp_detect=Z_amp_detect,
                                        Z_amp_source=Z_amp_source,
                                        source_q=source_q,
                                        detect_q=detect_q,
                                        virtual_detuning=virtual_detuning,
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
        Exper_config.get_All_info(detect_q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,detect_q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,detect_q,Save_additional_args+mission['title'],id,start_time,end_time)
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

Raw_data_v_ramsey, Process_data_v_ramsey, id_v_ramsey  = Virtual_Z_Ramsey(Z_amp_detect   = 0,
                                                                          Z_amp_source   = 0.1,   
                                                                          timeinterval = 8*1e-9, # free evolution time interval
                                                                          timestep     = 50, # free evolution timesteps
                                                                          Active_reset= False,
                                                                          Active_reset_buffer_time=5*1e-6,
                                                                          n_avg        = 200,
                                                                          run          = True,
                                                                          source_q='q0', #! source_q != detect_q
                                                                          detect_q ='q1', #! source_q != detect_q
                                                                          Save         = True,
                                                                          Save_additional_args="PA_off") 



#%%  Plot data: Virtual_Z_Ramsey -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_v_ramsey.meas_q
P_rescale=False
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=10)
anal_info=dict(f01= Exper_config.XY_data.f01[q],
               f01_spec=Anal_config.Zq_gate_data.Z_vs_f01_conversion[q],
               Fitted_detuning_versus_Z_voltage_guess_range= [-0.1,0]
               )
      
result_v_ramsey= Analysis_engine().Virtual_Z_Ramsey(Raw_data_v_ramsey,Process_data_v_ramsey)
Visualize().Virtual_Z_Ramsey(Raw_data_v_ramsey,Process_data_v_ramsey,result_v_ramsey, plot_info,anal_info,Save_figure,Save_graph_path,id_v_ramsey) 

