from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%% Rabi -------------------------------------------------------------------------------------------------------------------------

def Rabi(XY_amp:float, XY_duration:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,points:int=200,run:bool=True,XY_theta:str='X_theta',q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= Rabi_sche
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
                        XY_theta='X_theta',
                        )
    if run:
        mission=dict(title="Rabi",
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
                        add_kwargs=dict(XY_duration='%E' %XY_duration,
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
       sched_kwargs["XY_amp"]= sweep_para.reshape(sweep_para.shape or (1,))
       pulse_preview(Exper_config.device,sche_func,sched_kwargs)
       return None, None, None 
    
"""
Single readout pulse + single XY pulse for the specific qubit "q".
XY pulse (t<<T2) prepares the qubit at the almost pure state. Default XY pulse IF is 100*1e6
This measurement sets the default f01,XY IF, all readout and dc-offset condition in "Exper_config".
Then, sweep the amplitude of XY pulse with a fixed duration.
I.e., sweep the XY amplitude range [0 , XY_amp].
"""

Raw_data_rabi, Process_data_rabi, id_rabi  =  Rabi(XY_amp      = 1,  # XY amplitude max
                                                    XY_duration = 80*1e-9, #fixed XY duration
                                                    Active_reset= False,
                                                    Active_reset_buffer_time=3*1e-6,
                                                    n_avg       = 200,
                                                    points      = 101, # XY amplitude points
                                                    run          = True,
                                                    XY_theta    = 'X_theta', # X_theta or Y_theta 
                                                    q           = 'q3',
                                                    Save        = True,
                                                    Save_additional_args="PA_off") 

#%% Plot data: Rabi -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_rabi.meas_q
P_rescale=False
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))
   
result_rabi= Analysis_engine().Rabi(Raw_data_rabi,Process_data_rabi)
Visualize().Rabi(Raw_data_rabi,Process_data_rabi,result_rabi, plot_info,Save_figure,Save_graph_path,id_rabi) 

        
#%% Update pi_01_amplitude and pi_01_duration -------------------------------------------------------------------------------------------------------------------------

update= True
q= Raw_data_rabi.meas_q

if update:
    Update_XY_gate.pi_01_amp(Exper_config,q,value=result_rabi.attrs['pi_2'])
    Update_XY_gate.pi_01_Du(Exper_config,q,value=result_rabi.attrs['pi_Du'])  



#%%  Ramsey -------------------------------------------------------------------------------------------------------------------------
def Ramsey(detuning:float,timeinterval:float,timestep:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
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
        mission=dict(title="Ramsey",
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

Raw_data_ramsey, Process_data_ramsey, id_ramsey  = Ramsey(detuning   = 0.7e6, # detuning span of pi_2 pulses with the default f01
                                                        timeinterval = 0.2*1e-6, # free evolution time interval
                                                        timestep     = 100, # free evolution timesteps
                                                        Active_reset= True,
                                                        Active_reset_buffer_time=2*1e-6,
                                                        n_avg        = 300,
                                                        run          = True,
                                                        q            = 'q3',
                                                        times        = 50 , # repeated times
                                                        Save         = True,
                                                        Save_additional_args="PA_off") 



#%%  Plot data: Ramsey -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ramsey.meas_q
P_rescale=False
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=10)

      
result_ramsey= Analysis_engine().Ramsey(Raw_data_ramsey,Process_data_ramsey)
Visualize().Ramsey(Raw_data_ramsey,Process_data_ramsey,result_ramsey, plot_info,Save_figure,Save_graph_path,id_ramsey) 


#%%   Ramsey spec: precise qubit frequency determination -------------------------------------------------------------------------------------------------------------------------

def Ramsey_spec(detuning_span:float,timeinterval:float,timestep:float,f_points:int=11,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=1000,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Ramsey_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]      
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    freeDu_samples = np.linspace(0,timeinterval*timestep,timestep+1)
    xyf = ManualParameter(name="xyf")
    f01_samples = np.linspace(Exper_config.XY_data.f01[q]-detuning_span,Exper_config.XY_data.f01[q]+detuning_span,f_points)
    sched_kwargs = dict(q=q,
                        New_fxy=xyf,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission =  dict(title="Ramsey_spec",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_free_Du,
                        second_sweep=xyf,
                        first_samples=freeDu_samples,
                        second_samples=f01_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(Active_reset=Active_reset,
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
        sweep_para1= np.array(freeDu_samples[:n_s])
        sweep_para2= np.array(f01_samples[:2])
        sched_kwargs['freeduration']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['New_fxy']= sweep_para2.reshape(sweep_para2.shape or (1,))[1]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None

"""
Single readout pulse + two pi_2 pulses for the specific qubit "q".
About more detail physics, please see the paper.
This measurement sets the default pi pulse information, all readout and dc-offset condition in "Exper_config".
Then, 'first sweep' the free evolution time between two pi_2 pulses.
I.e., range [0 , timeinterval*timestep].
"Second sweep" the detuning span of pi_2 pulses.
I.e., range [-detuning_span , detuning_span].
"""    

Raw_data_ramseyspec, Process_data_ramseyspec,id_ramseyspec= Ramsey_spec(detuning_span = 8*1e6, # detuning span of pi_2 pulses with the default f01
                                                                        timeinterval  = 8*1e-9, # free evolution time interval
                                                                        timestep      = 100, # free evolution timesteps
                                                                        f_points      = 41, # detuning span points
                                                                        Active_reset = True,
                                                                        Active_reset_buffer_time = 2*1e-6,
                                                                        n_avg         = 100,
                                                                        run           = True,
                                                                        q             = 'q0',
                                                                        Save          = True,
                                                                        Save_additional_args="PA_off") 

 #%%   Plot data: Ramsey_spec -------------------------------------------------------------------------------------------------------------------------

P_rescale= True
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_ramseyspec.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=10, 
               readout_qubit_info=True,
               color_bound=True,
               bound_value=[0,1])
fit_info= dict(fit_window_data_index= [[0, 18],[22,40]])      
result_ramseyspec= Analysis_engine().Ramsey_spec(Raw_data_ramseyspec,Process_data_ramseyspec)
Ramsey_F_fit= Visualize().Ramsey_spec(Raw_data_ramseyspec,Process_data_ramseyspec,result_ramseyspec, plot_info,fit_info,Save_figure,Save_graph_path,id_ramseyspec) 

#%%  Update precise qubit frequency -------------------------------------------------------------------------------------------------------------------------

update= True        
q= Raw_data_ramseyspec.meas_q

if update:        
   Update_XY_gate.f01(Exper_config,q,Ramsey_F_fit['central'])
   print('Accurate f_01=', Ramsey_F_fit['central']/1e9,'GHz')


#%%  Zgate_Ramsey -------------------------------------------------------------------------------------------------------------------------

def Zgate_Ramsey(detuning:float,timeinterval:float,timestep:float, Z_amp_min:float,Z_amp_max:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,Z_points:int=201,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    New_fxy= Exper_config.XY_data.f01[q]+detuning
    LO= New_fxy + Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    freeDu_samples = np.linspace(0,timeinterval*timestep,timestep+1)
    Z_bias = ManualParameter(name="Z_bias")
    Z_samples = np.linspace(Z_amp_min,Z_amp_max,Z_points)
    sche_func= Zgate_Ramsey_sche
    sched_kwargs = dict(q=q,
                        New_fxy=New_fxy,
                        freeduration=Para_free_Du,
                        Z_amp=Z_bias,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission =  dict(title="Zgate_Ramsey",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_free_Du,
                        second_sweep=Z_bias,
                        first_samples=freeDu_samples,
                        second_samples=Z_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=times,
                        add_kwargs=dict(detuning=detuning,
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
        sweep_para1= np.array(freeDu_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        sched_kwargs['freeduration']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[1]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None

"""
Single readout pulse + two pi_2 pulses + single Z pulse for the specific qubit "q".
About more detail physics, please see the paper.
This measurement sets the default pi pulse information, all readout and dc-offset condition in "Exper_config".
Then, 'first sweep' the free evolution time between two pi_2 pulses.
I.e., range [0 , timeinterval*timestep].
"Second sweep" the Z pulse amplitude
I.e., range [Z_amp_min , Z_amp_max].
"""    

Raw_data_Zramsey, Process_data_Zramsey, id_Zramsey =  Zgate_Ramsey(detuning     = 0e6,
                                                                    timeinterval = 2*1e-6,  # free evolution time interval
                                                                    timestep     = 10,  # free evolution timesteps
                                                                    Z_amp_min    = -0.005, # Z amplitude min
                                                                    Z_amp_max    = 0.005, # Z amplitude max
                                                                    Active_reset= False,
                                                                    Active_reset_buffer_time=3*1e-6,
                                                                    n_avg        = 300,
                                                                    Z_points     = 6, # Z amplitude points
                                                                    run          = False,
                                                                    q            = 'q3',
                                                                    times        =  1, # repeated times
                                                                    Save         = False,
                                                                    Save_additional_args="PA_off") 
    

#%%  Plot data: Zgate Ramsey -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=False
q= Raw_data_Zramsey.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               plot_data_above_threshold=False,
               threshold_low=0,threshold_high=1, #unit: us
               times_idx=0,
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
      
result_Zramsey= Analysis_engine().Zgate_Ramsey(Raw_data_Zramsey,Process_data_Zramsey)
Visualize().Zgate_Ramsey(Raw_data_Zramsey,Process_data_Zramsey,result_Zramsey, plot_info,Save_figure,Save_graph_path,id_Zramsey) 
    
            
#%% T1 -------------------------------------------------------------------------------------------------------------------------

def T1(timeinterval:float,timestep:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func=T1_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    samples = np.linspace(0,timeinterval*timestep,timestep+1)
    sched_kwargs = dict(q=q,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="T1",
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
                    add_kwargs=dict(Active_reset=Active_reset,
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
        sweep_para= np.array(samples[-1])
        sched_kwargs['freeduration']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None
  
"""
Single readout pulse + single pi pulse for the specific qubit "q".
About more detail physics, please see the paper.
This measurement sets the default pi pulse information, all readout and dc-offset condition in "Exper_config".
Then, sweep the free evolution time between pi and readout pulses.
I.e., range [0 , timeinterval*timestep].
"""      
Raw_data_t1, Process_data_t1, id_t1 = T1(timeinterval = 20*1e-6, # free evolution time interval
                                        timestep     = 50, # free evolution timesteps
                                        Active_reset= True,
                                        Active_reset_buffer_time=3*1e-6,
                                        n_avg        = 100,
                                        run          = True,
                                        q            = 'q3',
                                        times        = 1000, # repeated times
                                        Save         = True,  
                                        Save_additional_args="PA_off")


#%%  Plot data: T1 -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_t1.meas_q
P_rescale= True
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=3.73) #unit: hours
result_t1= Analysis_engine().T1(Raw_data_t1,Process_data_t1)
Visualize().T1(Raw_data_t1, Process_data_t1,result_t1,plot_info,Save_figure,Save_graph_path,id_t1)


        
#%% Z gate T1 -------------------------------------------------------------------------------------------------------------------------

def Zgate_T1(timeinterval:float,timestep:float, Z_amp_min:float,Z_amp_max:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,Z_points:int=201,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    freeDu_samples = np.linspace(0,timeinterval*timestep,timestep+1)
    Z_bias = ManualParameter(name="Z_bias")
    Z_samples = np.linspace(Z_amp_min,Z_amp_max,Z_points)
    sche_func= Zgate_T1_sche
    sched_kwargs = dict(q=q,
                        freeduration=Para_free_Du,
                        Z_amp=Z_bias,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission =  dict(title="Zgate_T1",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_free_Du,
                        second_sweep=Z_bias,
                        first_samples=freeDu_samples,
                        second_samples=Z_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=times,
                        add_kwargs=dict(Active_reset=Active_reset,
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
        sweep_para1= np.array(freeDu_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        sched_kwargs['freeduration']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[1]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None
    
"""
Single readout pulse + single pi pulse + single Z pulse for the specific qubit "q".
About more detail physics, please see the paper.
This measurement sets the default pi pulse information, all readout and dc-offset condition in "Exper_config".
Then, 'first sweep' the free evolution time between pi and readout pulses.
I.e., range [0 , timeinterval*timestep].
"Second sweep" the Z pulse amplitude
I.e., range [Z_amp_min , Z_amp_max].
"""    

Raw_data_zt1, Process_data_zt1, id_zt1 = Zgate_T1(timeinterval = 4*1e-6, # free evolution time interval
                                                    timestep     = 50, # free evolution timesteps
                                                    Z_amp_min    = -0.02, # Z amplitude min
                                                    Z_amp_max    = 0.02, # Z amplitude max
                                                    Active_reset= True,
                                                    Active_reset_buffer_time=3*1e-6,
                                                    n_avg        = 100,
                                                    Z_points     = 10, # Z amplitude points
                                                    run          = True,
                                                    q            = 'q3',
                                                    times        = 1, # repeated times
                                                    Save         = False,
                                                    Save_additional_args="PA_off")

#%%  Plot data: Z gate T1 -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=False
q= Raw_data_zt1.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               convert_bias_to_f01=False,
               Z_vs_f01_conversion=Anal_config.Zq_gate_data.Z_vs_f01_conversion[q],
               plot_data_above_threshold=False,
               threshold_low=0,threshold_high=1, #unit: us
               times_idx=0,
               linecut=0, 
               Realtime=False,total_exp_time=10,
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
     
result_zt1= Analysis_engine().Zgate_T1(Raw_data_zt1,Process_data_zt1)
Visualize().Zgate_T1(Raw_data_zt1,Process_data_zt1,result_zt1, plot_info,Save_figure,Save_graph_path,id_zt1)             

#%% Spin echo -------------------------------------------------------------------------------------------------------------------------

def Spin_echo(timeinterval:float,timestep:float,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,n_avg:int=300,run:bool=True,q='q0',times=1,Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= Spin_echo_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    samples = np.linspace(0,timeinterval*timestep,timestep+1)
    sched_kwargs = dict(q=q,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="Spin echo",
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
                    add_kwargs=dict(Active_reset=Active_reset,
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
        sweep_para= np.array(samples[-1])
        sched_kwargs['freeduration']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None
  

Raw_data_t2e, Process_data_t2e, id_t2e = Spin_echo(timeinterval = 10*1e-6, # free evolution time interval
                                                    timestep     = 60, # free evolution timesteps
                                                    Active_reset= False,
                                                    Active_reset_buffer_time=2*1e-6,
                                                    n_avg        = 200,
                                                    run          = True,
                                                    q            = 'q2',
                                                    times        = 1, # repeated times
                                                    Save         = False,  
                                                    Save_additional_args="PA_off")


#%%  Plot data: Spin echo -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_t2e.meas_q
P_rescale= False
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
                Realtime=False,total_exp_time=70/60) #unit: hours
result_t2e= Analysis_engine().Spin_echo(Raw_data_t2e,Process_data_t2e)
Visualize().Spin_echo(Raw_data_t2e, Process_data_t2e,result_t2e,plot_info,Save_figure,Save_graph_path,id_t2e)
