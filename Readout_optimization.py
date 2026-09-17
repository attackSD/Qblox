from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
# %matplotlib inline  # Notebook magic; not required by standard Python.

       
#%% Qubit_state_avg_timetrace -------------------------------------------------------------------------------------------------------------------------

def Qubit_state_avg_timetrace(trace_recordlength:float,n_avg:int=1000,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    sche_func = Trace_sche 
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Raw_data_collect = {}
    Save_data_collect= {}
    def state_dep_sched(ini_state):
        sched_kwargs = dict(q=q,
                            ini_state=ini_state,
                            Exper_config_input=Exper_config,
                            trace_recordlength=trace_recordlength,
                            )
        if run:
            mission =  dict(title="Qubit_state_avg_timetrace",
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
                            single_shot=True, #Same data acquisition type with single shot
                            n_avg_or_shots=n_avg,
                            real_imag=True,
                            times=1,
                            add_kwargs=dict(ini_state=ini_state,
                                            trace_recordlength=trace_recordlength),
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
    Exper_config.get_All_info(q)
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if run:
        Process_data= Data_processing().Qubit_state_trace_1Q(Raw_data_collect)
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect['g'].title
            id= Save_to_Mongo(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data, id
    return None,None,None 



Raw_data_collect_1Qt, Process_data_1Qt, id_1Qt= Qubit_state_avg_timetrace(trace_recordlength=16*1e-6,
                                                                            n_avg=1000,
                                                                            run=True,
                                                                            q='q0',
                                                                            Save=False,)

#%%  Plot data: Qubit_state_avg_timetrace -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_collect_1Qt['g'].meas_q
anal_info= dict(Digital_down_convert_IF=np.abs(Exper_config.Readout_data.LO[q]-Exper_config.Readout_data.R_F[q]),
                trace_recordlength=Raw_data_collect_1Qt['g'].add_kwargs['trace_recordlength'])

result_1Qt= Analysis_engine().Dummy(Raw_data_collect_1Qt,Process_data_1Qt)
Visualize().Qubit_state_Avgtimetrace(Raw_data_collect_1Qt,Process_data_1Qt,result_1Qt,anal_info,Save_figure,Save_graph_path,id_1Qt)

       
#%% Update R_inte_delay for "all qubits" here -------------------------------------------------------------------------------------------------------------------------

update= True
value= 204*1e-9
if update:
    for q in meas_device['qubit']:
        Update_Readout.R_inte_delay(Exper_config,q,value) 


#%% Qubit_state_single_shot -------------------------------------------------------------------------------------------------------------------------

def Qubit_state_single_shot(shots:int=1000,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,Reset_cycle:float=1,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Qubit_SS_sche  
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
            mission =  dict(title="Qubit-state_single_shot",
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
                            add_kwargs=dict(ini_state=ini_state,
                                            Active_reset=Active_reset,
                                            Active_reset_buffer_time=Active_reset_buffer_time,
                                            Reset_cycle=Reset_cycle,),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=True)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            Raw_data_collect[ini_state] = Raw_data
            Save_data_collect[ini_state] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})  
    state_dep_sched('g')
    state_dep_sched('e')
    Exper_config.get_All_info(q)
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if run:
        Process_data= Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect)
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect['g'].title
            id= Save_to_Mongo(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data, id
    return None,None,None




Raw_data_collect_1Qss, Process_data_1Qss, id_1Qss= Qubit_state_single_shot(shots = 10000,
                                                                           Active_reset= True,
                                                                           Active_reset_buffer_time=8*1e-6,
                                                                           Reset_cycle=1,
                                                                            run   = True,
                                                                            q     = 'q1',
                                                                            Save = False,
                                                                            Save_additional_args="PA_off")

#%% Plot data: Qubit_state_single_shot -------------------------------------------------------------------------------------------------------------------------
 
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_collect_1Qss['g'].meas_q
anal_info=dict(T1=126*1e-6, tau= Exper_config.Readout_data.R_integration[q],
               Reset_time=Exper_config.Reset_time,
               analysis_cloud_number=2, #2 or 4
               IQf_guess=[2*1e-3,-13*1e-3],
               IQd_guess=[-3*1e-3,-15*1e-3],
               f01=Exper_config.XY_data.f01[q])
result_1Qss= Analysis_engine().Qubit_state_single_shot_1Q(Process_data_1Qss,anal_info)
Visualize().Qubit_state_single_shot_1Q(Raw_data_collect_1Qss,Process_data_1Qss,result_1Qss,anal_info,Save_figure,Save_graph_path,id_1Qss)


#%% Update (Ig,Qg) (Ie,Qe) here -------------------------------------------------------------------------------------------------------------------------
"""To precisely perform the normalization, you should update ground/excited state position here """
update = True
q= Raw_data_collect_1Qss['g'].meas_q
if update:
    Update_Acquisition.g_state(Exper_config,q,[result_1Qss['Ig'],result_1Qss['Qg']])
    Update_Acquisition.e_state(Exper_config,q,[result_1Qss['Ie'],result_1Qss['Qe']])

#%% Update (Ig,Qg) (Ie,Qe) (If,Qf) (Id,Qd) here -------------------------------------------------------------------------------------------------------------------------
"""To precisely perform the normalization, you should update ground/excited state position here """
update = True
q= Raw_data_collect_1Qss['g'].meas_q
if update:
    Update_Acquisition.g_state(Exper_config,q,[result_1Qss['Ig'],result_1Qss['Qg']])
    Update_Acquisition.e_state(Exper_config,q,[result_1Qss['Ie'],result_1Qss['Qe']])
    Update_Acquisition.f_state(Exper_config,q,[result_1Qss['If'],result_1Qss['Qf']])
    Update_Acquisition.d_state(Exper_config,q,[result_1Qss['Id'],result_1Qss['Qd']])

    
#%% Readout_F_amp_full_optimization -------------------------------------------------------------------------------------------------------------------------

def Readout_F_amp_full_optimization(ro_f_center:float,ro_span_Hz:int,R_amp_low:float,R_amp_high:float,shots:int=1000,f_points:int=200,p_points:int=10,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Qubit_state_SS_heterodyne_spec_sched_nco
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c=set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)    
    amp_samples = np.linspace(R_amp_low,R_amp_high,p_points)
    ro_f_samples = np.linspace(ro_f_center-ro_span_Hz,ro_f_center+ro_span_Hz,f_points)
    freq = ManualParameter(name="frequency")
    ro_pulse_amp = ManualParameter(name="readout_amp")
    def state_dep_sched(ini_state,data,data_save):
        sched_kwargs =dict(frequency=freq,
                            q=q,
                            ini_state= ini_state,
                            R_amp_given = ro_pulse_amp,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            powerDep=True,
                            )
        revised_times,revise_shots= Single_shot_memory_handler(f_points,shots)
        if run:
                mission =  dict(title="Readout_F_amp_full_optimization",
                                meas_q=q,
                                quantum_device_input=Exper_config.device,
                                meas_ctrl=meas_ctrl,
                                sweep_degree=2,
                                schedule_info=sched_kwargs,
                                schedule_func=sche_func,
                                first_sweep=freq,
                                second_sweep=ro_pulse_amp,
                                first_samples=ro_f_samples,
                                second_samples=amp_samples,
                                single_shot=True,
                                n_avg_or_shots=revise_shots,
                                real_imag=True,
                                times=revised_times,
                                add_kwargs=dict(ini_state=ini_state,
                                                Active_reset=Active_reset,
                                                Active_reset_buffer_time=Active_reset_buffer_time,
                                                ),
                                )
                Raw_data= Measurement_Master(mission)
                Raw_data.Run(multiplexed=False,active_reset=Active_reset)
                Save_data= Measurement_Save(mission,Raw_data.data_save)
                data[ini_state] = Raw_data
                data_save[ini_state] = Save_data
        else:
            sweep_para1= np.array(ro_f_samples[:n_s])
            sweep_para2= np.array(amp_samples[:1])
            sched_kwargs['frequency']= sweep_para1.reshape(sweep_para1.shape or (1,))
            sched_kwargs['R_amp_given']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
        data,data_save={},{}
        state_dep_sched('g',data,data_save)
        state_dep_sched('e',data,data_save)
        
        Raw_data_collect= data
        Save_data_collect= data_save 
        Process_data_collect= Data_processing().Qubit_state_single_shot_1Q_map(data)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect['g'].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data_collect, id
    else:        
        data = {}
        data_save={}
        state_dep_sched('g',data,data_save)
        state_dep_sched('e',data,data_save)
        return None,None,None
 




Raw_data_R_full_opt,Process_data_R_full_opt,id_R_full_opt = Readout_F_amp_full_optimization(ro_f_center   = 4.9123*1e9,
                                                                                            ro_span_Hz    = 0.5e6,
                                                                                            R_amp_low     = 0.05, 
                                                                                            R_amp_high    = 0.2, 
                                                                                            shots         = 1000,
                                                                                            f_points      = 201,
                                                                                            p_points      = 11,
                                                                                            Active_reset= True,
                                                                                            Active_reset_buffer_time=5*1e-6,
                                                                                            run           = True,
                                                                                            q             = 'q1',
                                                                                            Save          = True,
                                                                                            Save_additional_args="PA_off")


#%%   Plot data: Readout_F_amp_full_optimization -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_R_full_opt['g'].meas_q

anal_info=dict(T1=55*1e-6, tau= Exper_config.Readout_data.R_integration[q],
               f01=Exper_config.XY_data.f01[q])
fit_info=dict(target_Ql=200000,electric_delay=None, # if electric_delay != None => electric_delay is fixed by given value when fitting
              f_bare_given=4.912*1e9,fit_amp_index=[0,-1]) # indicate the amplitude fitting range (index) 
plot_info=dict(linecut_p=-1,
               linecut_f=11,
               plot_amp_index=[0,-1]) # indicate the amplitude range (index) of
                                      # readout frequency vs amplitude map
 
result_R_full_opt= Analysis_engine().Readout_amp_F_optimization_1Q(Raw_data_R_full_opt,Process_data_R_full_opt,anal_info)
f_bare_info= Visualize().Readout_amp_F_optimization_1Q(Raw_data_R_full_opt,Process_data_R_full_opt,result_R_full_opt,plot_info,fit_info,Save_figure,Save_graph_path,id_R_full_opt)

#%%  Update effective bare frequency function parameters -------------------------------------------------------------------------------------------------------------------------
update= True
q= Raw_data_R_full_opt['g'].meas_q

if update:
    Update_Readout_analysis.f_eff_bare(Anal_config,q,f_bare_info)


        
        
#%% Readout_amp_optimization -------------------------------------------------------------------------------------------------------------------------

def Readout_amp_optimization(R_amp_low:float,R_amp_high:float,shots:int=1000,points:int=200,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= Qubit_amp_SS_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c=set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    f_bare_info= Anal_config.Readout_data.f_eff_bare[q]
    amp_samples = np.linspace(R_amp_low,R_amp_high,points)
    ro_f_samples= f_eff_bare_func(amp_samples,f_bare_info['a'],f_bare_info['b'],f_bare=f_bare_info['f_bare'])
    def state_dep_sched(ini_state,amp,freq,data,data_save):
        sched_kwargs =dict(frequency=freq,
                            q= q,
                            ini_state= ini_state,
                            R_amp_given=amp,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
        
        if run:
            mission =  dict(title="Readout_amp_optimization",
                            meas_q=q,
                            quantum_device_input=Exper_config.device,
                            meas_ctrl=meas_ctrl,
                            sweep_degree=None,
                            schedule_info=sched_kwargs,
                            schedule_func=sche_func,
                            first_sweep=None,
                            second_sweep=None,
                            first_samples=ro_f_samples, #Here, first_samples and second_samples sweep at the same time
                            second_samples=amp_samples,
                            single_shot=True,
                            n_avg_or_shots=shots,
                            real_imag=True,
                            times=1,
                            add_kwargs=dict(ini_state=ini_state,
                                            Active_reset=Active_reset,
                                            Active_reset_buffer_time=Active_reset_buffer_time,
                                            ),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            data[ini_state] = Raw_data
            data_save[ini_state] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
        for i in range(points):
            print("\033[32m R_amp & R_F sweep idx= %.0f  \033[0m" %(i))
            data = {}
            data_save={}
            state_dep_sched('g',amp_samples[i],ro_f_samples[i],data,data_save)
            state_dep_sched('e',amp_samples[i],ro_f_samples[i],data,data_save)
            Process_data_collect.append(Data_processing().Qubit_state_single_shot_1Q(data))
            Raw_data_collect.append(data)
            Save_data_collect.append(data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect[0]['g'].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data_collect, id
    else:        
        data = {}
        data_save={}
        state_dep_sched('g',amp_samples[0],ro_f_samples[0],data,data_save)
        state_dep_sched('e',amp_samples[0],ro_f_samples[0],data,data_save)
        return None,None,None



 #This R_amp optimization is based on the R_amp vs f_eff_bare relation

Raw_data_R_amp_opt,Process_data_R_amp_opt,id_R_amp_opt = Readout_amp_optimization(R_amp_low  = 0.05,
                                                                                    R_amp_high = 0.2,
                                                                                    shots      = 5000,
                                                                                    points     = 41,
                                                                                    Active_reset= True,
                                                                                    Active_reset_buffer_time=5*1e-6,
                                                                                    run        = True,
                                                                                    q          = 'q1',
                                                                                    Save       = True,
                                                                                    Save_additional_args="PA_off")



#%%   Plot data: Readout_amp_optimization -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_R_amp_opt[0]['g'].meas_q
anal_info=dict(T1=55*1e-6, tau= Exper_config.Readout_data.R_integration[q], 
               f01=Exper_config.XY_data.f01[q],
                fixed_sigma_on=False,
               fixed_sigma_value=0.00029527029544245965,)
plot_info=dict(linecut=-1)


result_R_amp_opt= Analysis_engine().Readout_amp_optimization_1Q(Raw_data_R_amp_opt,Process_data_R_amp_opt,anal_info)
Visualize().Readout_amp_optimization_1Q(Raw_data_R_amp_opt,Process_data_R_amp_opt,result_R_amp_opt,plot_info,Save_figure,Save_graph_path,id_R_amp_opt)

        
         
#%%  Update both readout amplitude and corresponding effective bare frequency -------------------------------------------------------------------------------------------------------------------------
update= True #! Need to do "Qubit_state_single_shot" and update threshold again (if you want to do the active reset)
q= 'q1' #!  Don't forget to adjust
f_bare_info= Anal_config.Readout_data.f_eff_bare[q]
desired_R_amp = 0.1
desired_R_F   = f_eff_bare_func(desired_R_amp,f_bare_info['a'],f_bare_info['b'],f_bare_info['f_bare'])
    
if update:
    Update_Readout.R_amp(Exper_config,q,desired_R_amp)
    Update_Readout.R_F(Exper_config,q,desired_R_F)

        
#%% Readout_inte_optimization -------------------------------------------------------------------------------------------------------------------------

def Readout_inte_optimization(R_inte_min:float,R_inte_resolution:float,R_inte_step:int,shots:int=1000,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= Qubit_inte_SS_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c=set_LO_frequency(Exper_config.device,q=q, type='xy',LO_frequency=LO)
    R_inte_max=R_inte_min+R_inte_resolution*R_inte_step
    points= R_inte_step+1
    inte_samples = np.linspace(R_inte_min,R_inte_max,points)

    def state_dep_sched(ini_state,inte,data,data_save):
        R_duration_given,R_integration_given={},{}
        R_duration_given[q]=inte
        R_integration_given[q]=inte
        sched_kwargs = dict(q= q,
                            ini_state= ini_state,
                            R_duration_given=R_duration_given,
                            R_integration_given=R_integration_given,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
        mission =  dict(title="Readout_inte_optimization",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=None,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=None,
                        second_sweep=None,
                        first_samples=inte_samples, 
                        second_samples=None,
                        single_shot=True,
                        n_avg_or_shots=shots,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(ini_state=ini_state,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,
                                        ),
                        )
        if run:
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            data[ini_state] = Raw_data
            data_save[ini_state] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
        for i in range(points):
            print("\033[32m R_inte sweep idx= %.0f  \033[0m" %(i))
            data = {}
            data_save={}
            state_dep_sched('g',inte_samples[i],data,data_save)
            state_dep_sched('e',inte_samples[i],data,data_save)
            Process_data_collect.append(Data_processing().Qubit_state_single_shot_1Q(data))
            Raw_data_collect.append(data)
            Save_data_collect.append(data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect[0]['g'].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data_collect, id
    else:        
        data = {}
        data_save={}
        state_dep_sched('g',inte_samples[0],data,data_save)
        state_dep_sched('e',inte_samples[0],data,data_save)
        return None,None,None


Raw_data_R_inte_opt,Process_data_R_inte_opt,id_R_inte_opt =  Readout_inte_optimization( R_inte_min        = 100e-9,
                                                                                        R_inte_resolution = 250e-9, 
                                                                                        R_inte_step       = 50,
                                                                                        shots             = 5000,
                                                                                        Active_reset      = True,
                                                                                        Active_reset_buffer_time=1.5*1e-6,
                                                                                        run               = True,
                                                                                        q                 = 'q1',
                                                                                        Save              = True,
                                                                                        Save_additional_args="PA_off")



#%%   Plot data: Readout_inte_optimization -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_R_inte_opt[0]['g'].meas_q
anal_info=dict(T1=55*1e-6, tau= Exper_config.Readout_data.R_integration[q], 
               f01=Exper_config.XY_data.f01[q])
plot_info=dict(linecut=9,Target_Fs_value=0.99) 

 
result_R_inte_opt= Analysis_engine().Readout_inte_optimization_1Q(Raw_data_R_inte_opt,Process_data_R_inte_opt,anal_info)
Visualize().Readout_inte_optimization_1Q(Raw_data_R_inte_opt,Process_data_R_inte_opt,result_R_inte_opt,plot_info,Save_figure,Save_graph_path,id_R_inte_opt)

        
#%%  Update both Readout_duration and integration time here -------------------------------------------------------------------------------------------------------------------------
update= True 
desired_R_pulse_time= 800*1e-9
q= Raw_data_R_inte_opt[0]['g'].meas_q

if update:
    Update_Readout.R_pulse_time(Exper_config,q,desired_R_pulse_time)
       
       



#%% Ac-stark shift => readout photon calibration -------------------------------------------------------------------------------------------------------------------------

def Ac_stark_shift(Starkamp_start:float,Starkamp_end:float,xyamp:float,xyf_LO:float,xyf_start:float=4e9,xyf_end:float=4.2e9,n_avg:int=1000,Starkamp_points:int=11,f_points:int=201,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
    sche_func= Ac_stark_sche
    freq = ManualParameter(name="Frequency")
    Starkamp = ManualParameter(name="Starkamp")
    f01_samples = np.linspace(xyf_start,xyf_end,f_points)
    Starkamp_samples = np.linspace(Starkamp_start,Starkamp_end,Starkamp_points)
    
    spec_sched_kwargs = dict(frequencies=freq,
                            q=q,
                            Stark_amp=Starkamp,
                            spec_amp=xyamp,
                            spec_Du=100*1e-6,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    if run:
        mission=dict(title="Ac_stark_shift",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=2,
                    schedule_info=spec_sched_kwargs,
                    schedule_func=sche_func,
                    first_sweep= freq,
                    second_sweep= Starkamp,
                    first_samples=f01_samples,
                    second_samples=Starkamp_samples,
                    single_shot=False,
                    n_avg_or_shots=n_avg,
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                    spec_Du='%E' %spec_sched_kwargs['spec_Du'],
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
        sweep_para2= np.array(Starkamp_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['Stark_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
    return None, None, None
    

Raw_data_acss, Process_data_acss, id_acss = Ac_stark_shift( Starkamp_start=0.001,
                                                            Starkamp_end=0.10,  
                                                            xyamp=0.05,
                                                            xyf_LO=3.2e9,
                                                            xyf_start=3.04e9,
                                                            xyf_end=3.07e9,
                                                            n_avg=100,
                                                            Starkamp_points=41,
                                                            f_points=301,
                                                            Active_reset=False,
                                                            Active_reset_buffer_time=3*1e-6,
                                                            run=True,
                                                            q='q1',
                                                            Save=True,
                                                            Save_additional_args="PA_off")


#%% Plot data: Ac_stark_shift -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_acss.meas_q
P_rescale=True
plot_info=dict(P_rescale=P_rescale, #normalize contrast to population
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=0,
               readout_qubit_info=True,
               color_bound=True,
               bound_value=[0,1])

fit_info=dict(fit_window_data_index=[0,21],
              given_factors=dict(circuit_scheme="Notch_type", # Notch_type or Purcell_filter
                                 kc=1.43*1e6,
                                 ki=0.074*1e6,
                                 X_eff=1.3709*1e6,
                                 # Midpoint Notch calibration: use the actual absolute
                                 # q.ro clock for both resonator and applied-tone references.
                                 f_eff_bare=Exper_config.Readout_data.R_F[q],
                                 kin= 10*1e6,  #! Only use it in "Purcell_filter"
                                 kout=150*1e6, #! Only use it in "Purcell_filter"
                                 f_f= 6*1e9,   #! Only use it in "Purcell_filter"
                                 R_F=Exper_config.Readout_data.R_F[q]),
                                 target_average_photon_number=9, #! Use it to predict the wiring attenuation     
                                 ro_output_att=Exper_config.Readout_data.output_att[q]) 


result_acss= Analysis_engine().Ac_stark_shift(Raw_data_acss,Process_data_acss)
Ac_info= Visualize().Ac_stark_shift(Raw_data_acss,Process_data_acss,result_acss,fit_info,plot_info,Save_figure,Save_graph_path,id_acss)

#%% Update ac-Stark shift function parameters -------------------------------------------------------------------------------------------------------------------------
update= True
q= Raw_data_acss.meas_q
Ac_info_rev= {}
Ac_info_rev[Exper_config.Readout_data.pulse_type[q]]= Ac_info

if update:
    Update_Readout_analysis.ac_Stark(Anal_config,q,Ac_info_rev)



#%% RILB -------------------------------------------------------------------------------------------------------------------------

def RILB(Gate_number:int=40,Set_number:int=100,repeation:int=1,ring_down:float=1e-6,run:bool=True,q='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func= RILB_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Circuit_base= Random_I_X_circuit_base(Gate_number,Set_number)
    revised_times,revise_shots= Single_shot_memory_handler(Gate_number,repeation)
    def RILB_Set(Set_idx):
        sched_kwargs = dict(q=q,
                            Gate_number=Gate_number,
                            Set_idx=Set_idx,
                            Circuit_base=Circuit_base,
                            ring_down=ring_down,
                            Exper_config_input=Exper_config,
                            )
        if run:
            mission=dict(title="RILB",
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
                        n_avg_or_shots=revise_shots,
                        real_imag=True,
                        times=revised_times,
                        add_kwargs=dict(Circuit_base=Circuit_base,
                                        ring_down=ring_down,
                                        Set_number=Set_number,
                                        Gate_number=Gate_number),
                        )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=False,default_num_channels=Gate_number)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            return dict(Raw_data=Raw_data,Save_data=Save_data)
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)

    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data_collect,Save_data_collect=[],[]
        for i in range(Set_number):
            print("\033[32m Sets sweep idx= %.0f  \033[0m" %(i))
            result=RILB_Set(i)
            Raw_data_collect.append(result['Raw_data'])
            Save_data_collect.append(result['Save_data'])
        Process_data= None#Data_processing().
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect[0].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None
        return Raw_data_collect, Process_data, id
    else:
        RILB_Set(0)
    return None, None, None
  

Raw_data_RILB, Process_data_RILB, id_RILB =RILB(Gate_number=40,
                                                Set_number=98,
                                                repeation    =3000,
                                                ring_down= 1.5e-6,
                                                run          = False,
                                                q            = 'q0',
                                                Save         = False,  
                                                Save_additional_args="PA_off")


#%% Plot data: RILB -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_RILB[0].meas_q
P_rescale=True
plot_info=dict(IQ_g=Exper_config.Acquisition_data.IQ_g[q],  
               IQ_e=Exper_config.Acquisition_data.IQ_e[q],
               linecut=0,)

Process_data_RILB= Data_processing().RILB_map(Raw_data_RILB)
result_RILB= Analysis_engine().RILB(Raw_data_RILB,Process_data_RILB,plot_info)
#Visualize().RILB(Raw_data_RILB,Process_data_RILB,result_RILB,fit_info,plot_info,Save_figure,Save_graph_path,id_RILB)




#%% Readout_pulse_shape_full_optimization 

def Readout_pulse_shape_full_optimization(Monitor_args:dict,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str='',Photon_simulation_args:dict=None,Photon_simulation_result:dict=None,R_amp_list:list=None,T_op_list:list=None):
    save_time_info={}
    sche_func = Readout_opt_abc_sche  
    shots= Monitor_args['shots']
    ringdown= Monitor_args['ringdown']
    if (R_amp_list is None) != (T_op_list is None):
        raise ValueError('Provide both R_amp_list and T_op_list, or neither.')
    if R_amp_list is None:
        ope_max=Monitor_args['operation_time_start']+Monitor_args['operation_time_resolution']*Monitor_args['ope_step']
        ope_points= Monitor_args['ope_step']+1
        operation_time_samples = np.linspace(Monitor_args['operation_time_start'],ope_max,ope_points)
        R_amp_samples= np.linspace(Monitor_args['R_amp_start'],Monitor_args['R_amp_end'],Monitor_args['R_amp_points'])
    else:
        R_amp_samples=np.asarray(R_amp_list,dtype=float)
        operation_time_samples=np.asarray(T_op_list,dtype=float)
        if R_amp_samples.ndim != 1 or R_amp_samples.size == 0:
            raise ValueError('R_amp_list must be a non-empty one-dimensional list.')
        if operation_time_samples.ndim != 1 or operation_time_samples.size == 0:
            raise ValueError('T_op_list must be a non-empty one-dimensional list.')
        ope_points=len(operation_time_samples)
    Raw_data_collect = {}
    Save_data_collect= {}

    if Photon_simulation_args is not None and Photon_simulation_result is not None:
        raise ValueError('Provide Photon_simulation_args or Photon_simulation_result, not both.')
    if Photon_simulation_args is not None:
        if R_amp_list is None:
            Photon_simulation_result = Readout_pulse_shape_simulation(Monitor_args,Photon_simulation_args)
        else:
            Photon_simulation_result = Readout_pulse_shape_photon_pre_screen(R_amp_samples,operation_time_samples,Photon_simulation_args)

    simulation_candidate_map={}
    valid_candidate_index=None
    if Photon_simulation_result is not None:
        if not np.allclose(R_amp_samples,Photon_simulation_result['R_amp_samples']) or not np.allclose(operation_time_samples,Photon_simulation_result['operation_time_samples']):
            raise ValueError('Photon_simulation_result does not match the current R_amp/T_op scan grid.')
        simulation_candidate_map={(item['amp_index'],item['duration_index']):item for item in Photon_simulation_result['candidate_table']}
        valid_candidate_index=set(Photon_simulation_result['valid_index'])
        print('\033[32m Photon pre-screen: %.0f / %.0f candidates satisfy n_th at T_op. \033[0m' %(len(valid_candidate_index),len(simulation_candidate_map)))
        if len(valid_candidate_index)==0:
            print('\033[33m No candidate passed the photon pre-screen; no hardware measurement was started. \033[0m')
            return [],[],None

    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)

    def exp_dep_sched(exp_type,R_amp_in,R_pulse_time_in,ringdown_in,data,data_save,simulation_candidate=None):
        sched_kwargs = dict(q=q,
                            exp_type=exp_type,
                            ringdown=ringdown_in,
                            R_amp_in=R_amp_in,
                            R_pulse_time_in=R_pulse_time_in,
                            Exper_config_input=Exper_config
                            )
        if run:
            mission_add_kwargs=dict(exp_type=exp_type,
                                    R_amp_samples=R_amp_samples,
                                    T_op_samples=operation_time_samples,
                                    R_pulse_time=R_pulse_time_in,
                                    ringdown=ringdown_in)
            if simulation_candidate is not None:
                mission_add_kwargs.update(photon_simulation=simulation_candidate)
            mission =  dict(title="Readout_pulse_shape_full_optimization",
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
                            add_kwargs=mission_add_kwargs,
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=False,default_num_channels=2)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            data[exp_type] = Raw_data
            data_save[exp_type] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
        for i in range(len(R_amp_samples)):
            Raw_data,Save_data,Process_data=[],[],[]
            print("\033[32m R_amp sweep idx= %.0f  \033[0m" %(i))
            for j in range(ope_points):
                data = {}
                data_save={}
                candidate=simulation_candidate_map.get((i,j))
                if valid_candidate_index is not None and (i,j) not in valid_candidate_index:
                    Raw_data.append(None)
                    Save_data.append(None)
                    Process_data.append(None)
                    continue
                if candidate is None:
                    R_pulse_time_in=operation_time_samples[j]
                    ringdown_in=ringdown
                else:
                    R_pulse_time_in=candidate['R_pulse_time']
                    ringdown_in=candidate.get('ringdown',ringdown)
                exp_dep_sched('a',R_amp_samples[i],R_pulse_time_in,ringdown_in,data,data_save,candidate)
                exp_dep_sched('b',R_amp_samples[i],R_pulse_time_in,ringdown_in,data,data_save,candidate)
                exp_dep_sched('c',R_amp_samples[i],R_pulse_time_in,ringdown_in,data,data_save,candidate)
                Raw_data.append(data)
                Save_data.append(data_save)
                Process_data.append(Data_processing().Readout_abc_calibration(data))
            Raw_data_collect.append(Raw_data)
            Save_data_collect.append(Save_data)
            Process_data_collect.append(Process_data)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})

        if Save is True:
            first_saved_point=next((point for R_amp_data in Save_data_collect for point in R_amp_data if point is not None),None)
            if first_saved_point is None:
                id=None
            else:
                Save_additional_args+='_'
                title=Save_additional_args+first_saved_point['a'].title
                id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
                Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  

        return Raw_data_collect, Process_data_collect, id
    if valid_candidate_index is None:
        preview_index=(0,0)
    else:
        preview_index=next(iter(valid_candidate_index))
    data = {}
    data_save={}
    candidate=simulation_candidate_map.get(preview_index)
    if candidate is None:
        R_pulse_time_in=operation_time_samples[preview_index[1]]
        ringdown_in=ringdown
    else:
        R_pulse_time_in=candidate['R_pulse_time']
        ringdown_in=candidate.get('ringdown',ringdown)
    exp_dep_sched('a',R_amp_samples[preview_index[0]],R_pulse_time_in,ringdown_in,data,data_save,candidate)
    exp_dep_sched('b',R_amp_samples[preview_index[0]],R_pulse_time_in,ringdown_in,data,data_save,candidate)
    exp_dep_sched('c',R_amp_samples[preview_index[0]],R_pulse_time_in,ringdown_in,data,data_save,candidate)
    return None,None,None



#%% Step 2: Readout pulse filter

# Analysis only. Direct mode is for model validation; filtered mode screens a
# 2-D R_amp x T_op grid. Neither path constructs or runs a measurement schedule.
pulse_filter_enabled = False
pulse_filter_q = 'q0'
pulse_filter_pulse_type = 'Gaussian'
pulse_filter_pulse_shape_info = {}
pulse_filter_time_step = 1e-9
# This device/readout-chain calibration source may differ from the candidate
# pulse waveform. None deterministically uses the configured readout pulse type.
pulse_filter_calibration_pulse_type = None

# Direct mode: filter=False
pulse_filter_R_amp = None
pulse_filter_R_pulse_time = 341e-9
pulse_filter_ringdown = 159e-9

# Filter mode: filter=True
pulse_filter_R_amp_list = [0.05, 0.1]
pulse_filter_T_op_list = [400e-9, 500e-9]
pulse_filter_n_max = 40
pulse_filter_n_th = 1
pulse_filter_duration_step = 1e-9

# Execution
if not pulse_filter_enabled:
    # Model-validation mode: simulate and later measure exactly these pulse
    # parameters. The drive is off during ringdown. None uses
    # Exper_config.Readout_data.R_amp[pulse_filter_q].
    pulse_filter_result = Readout_pulse_filter_from_ac_stark(
        q=pulse_filter_q,
        R_amp=pulse_filter_R_amp,
        R_pulse_time=pulse_filter_R_pulse_time,
        ringdown=pulse_filter_ringdown,
        pulse_type=pulse_filter_pulse_type,
        pulse_shape_info=pulse_filter_pulse_shape_info,
        time_step=pulse_filter_time_step,
        exper_config=Exper_config,
        anal_config=Anal_config,
        calibration_pulse_type=pulse_filter_calibration_pulse_type,
        filter_enabled=False,
    )
    selected_pulse_spec = pulse_filter_result['selected_pulse_spec']
    selected_pulse_simulation = pulse_filter_result['selected_pulse_simulation']

    print('Step 2 direct photon simulation:')
    print('q =', selected_pulse_spec['q'])
    print('R_amp =', selected_pulse_spec['R_amp'], '('+selected_pulse_spec['R_amp_source']+')')
    print('T_op [ns] =', selected_pulse_spec['T_op']*1e9)
    print('pulse type =', selected_pulse_spec['pulse_type'])
    print('R_pulse_time [ns] =', selected_pulse_spec['R_pulse_time']*1e9)
    print('ringdown [ns] =', selected_pulse_spec['ringdown']*1e9)
    print('n_peak =', selected_pulse_spec['n_peak'])
    print('n_residual =', selected_pulse_spec['n_residual'])
    Visualize().Readout_photon_simulation(
        selected_pulse_simulation,
        pulse_filter_result['photon_simulation_args'],
    )
else:
    # Parameter-screening mode: each R_amp x T_op pair searches for its
    # longest duration satisfying n_peak <= n_max and n_residual <= n_th.
    pulse_filter_result = Readout_pulse_filter_from_ac_stark(
        q=pulse_filter_q,
        R_amp_list=pulse_filter_R_amp_list,
        T_op_list=pulse_filter_T_op_list,
        pulse_type=pulse_filter_pulse_type,
        pulse_shape_info=pulse_filter_pulse_shape_info,
        n_max=pulse_filter_n_max,
        n_th=pulse_filter_n_th,
        time_step=pulse_filter_time_step,
        duration_step=pulse_filter_duration_step,
        exper_config=Exper_config,
        anal_config=Anal_config,
        calibration_pulse_type=pulse_filter_calibration_pulse_type,
        filter_enabled=True,
    )
    selected_pulse_spec = pulse_filter_result['selected_pulse_spec']
    selected_pulse_simulation = pulse_filter_result['selected_pulse_simulation']
    pulse_filter_pre_screen = pulse_filter_result['pre_screen_result']
    print('Step 2 readout pulse filter:')
    print('q =', pulse_filter_q)
    print('R_amp samples =', pulse_filter_R_amp_list)
    print('T_op samples [ns] =', [value*1e9 for value in pulse_filter_T_op_list])
    print('pulse type =', pulse_filter_pulse_type)
    print('valid candidates =', len(pulse_filter_pre_screen['valid_candidates']))
    print('rejected candidates =', len(pulse_filter_pre_screen['rejected_candidates']))


#%% Readout_pulse_shaping -------------------------------------------------------------------------------------------------------------------------

def resolve_readout_pulse_shaping_delay_grid(
        pi_pulse_delay_time: float | None,
        *,
        delay_step: float | None = None,
        delay_points: int | None = None,
        pre_meas_time: float,
):
    """Validate Step-3 timing and return ``(delay_step, delay_points)``.

    ``delay_step`` is authoritative when supplied.  ``delay_points`` remains
    a validated legacy input for existing callers that do not supply a step.
    """
    qblox_timing_grid = 4e-9
    timing_ratio_tolerance = 1e-9
    try:
        pi_pulse_delay_time = float(pi_pulse_delay_time)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Invalid Step-3 delay grid: pi_pulse_delay_time must be finite and positive."
        ) from error
    if not np.isfinite(pi_pulse_delay_time) or pi_pulse_delay_time <= 0:
        raise ValueError(
            "Invalid Step-3 delay grid: pi_pulse_delay_time must be finite and positive."
        )
    if not np.isfinite(pre_meas_time) or pre_meas_time < 0:
        raise ValueError(
            "Invalid Step-3 delay grid: pre_meas_time must be finite and non-negative."
        )
    pre_meas_time_ratio = pre_meas_time/qblox_timing_grid
    if not np.isclose(
            pre_meas_time_ratio,
            np.rint(pre_meas_time_ratio),
            rtol=0,
            atol=timing_ratio_tolerance,
    ):
        raise ValueError(
            "Invalid Step-3 delay grid: "
            f"pre_meas_time={pre_meas_time*1e9:g} ns must be an integer multiple "
            "of the Qblox 4 ns timing grid."
        )

    if delay_step is not None:
        try:
            delay_step = float(delay_step)
        except (TypeError, ValueError) as error:
            raise ValueError(
                "Invalid Step-3 delay grid: delay_step must be finite and positive."
            ) from error
        if not np.isfinite(delay_step) or delay_step <= 0:
            raise ValueError(
                "Invalid Step-3 delay grid: delay_step must be finite and positive."
            )
        delay_step_ratio = delay_step/qblox_timing_grid
        if not np.isclose(
                delay_step_ratio,
                np.rint(delay_step_ratio),
                rtol=0,
                atol=timing_ratio_tolerance,
        ):
            raise ValueError(
                "Invalid Step-3 delay grid: "
                f"delay_step={delay_step*1e9:g} ns is not an integer multiple "
                "of the Qblox 4 ns timing grid."
            )
        interval_count = pi_pulse_delay_time/delay_step
        if not np.isclose(
                interval_count,
                np.rint(interval_count),
                rtol=0,
                atol=timing_ratio_tolerance,
        ):
            raise ValueError(
                "Invalid Step-3 delay grid: "
                f"pi_pulse_delay_time={pi_pulse_delay_time*1e9:g} ns is not an "
                f"integer multiple of delay_step={delay_step*1e9:g} ns."
            )
        derived_delay_points = int(np.rint(interval_count)) + 1
        if delay_points is not None and delay_points != derived_delay_points:
            raise ValueError(
                "Invalid Step-3 delay grid: delay_step and delay_points are inconsistent; "
                f"delay_step derives {derived_delay_points} points, not {delay_points}."
            )
        return delay_step, derived_delay_points

    if isinstance(delay_points, bool) or not isinstance(delay_points, (int, np.integer)) or delay_points < 2:
        raise ValueError(
            "Invalid Step-3 delay grid: delay_points must be an integer greater than or equal to 2."
        )
    delay_step = pi_pulse_delay_time/(delay_points-1)
    delay_step_ratio = delay_step/qblox_timing_grid
    if not np.isclose(
            delay_step_ratio,
            np.rint(delay_step_ratio),
            rtol=0,
            atol=timing_ratio_tolerance,
    ):
        raise ValueError(
            "Invalid Step-3 delay grid: "
            f"pi_pulse_delay_time={pi_pulse_delay_time*1e9:g} ns and "
            f"delay_points={delay_points} produce delay_step={delay_step*1e9:g} ns, "
            "which is not compatible with the Qblox 4 ns timing grid. "
            "The delay step must be an integer multiple of 4 ns."
        )
    return delay_step, delay_points


def Readout_pulse_shaping_from_selected_pulse_spec(
        selected_pulse_spec: dict | None,
        *,
        xyf_LO: float,
        xyf_start: float = 4e9,
        xyf_end: float = 4.2e9,
        pi_pulse_delay_time: float | None = None,
        n_avg: int = 1000,
        delay_step: float | None = None,
        delay_points: int | None = None,
        f_points: int = 201,
        Active_reset: bool = False,
        Active_reset_buffer_time: float = 3*1e-6,
        run: bool = False,
        Save: bool = False,
        Save_additional_args: str = '',
):
    """Run or preview Step 3 using exactly one valid Step-2 pulse proposal.

    The spectroscopy sweep inputs remain explicit.  Pulse amplitude, duration,
    ringdown, waveform, and qubit are deliberately taken only from
    ``selected_pulse_spec``.
    """
    if selected_pulse_spec is None:
        raise ValueError(
            "Step 3 requires a valid selected_pulse_spec from the Step-2 readout pulse filter."
        )
    if not isinstance(selected_pulse_spec, dict):
        raise TypeError("selected_pulse_spec must be a dict returned by the Step-2 pulse filter.")
    required_keys = (
        "q", "R_amp", "R_pulse_time", "ringdown", "pulse_type",
        "pulse_shape_info", "T_op", "status", "can_use",
    )
    missing_keys = [key for key in required_keys if key not in selected_pulse_spec]
    if missing_keys:
        raise KeyError(
            "selected_pulse_spec is missing: " + ", ".join(missing_keys)
        )
    if selected_pulse_spec["can_use"] is not True:
        raise ValueError("Step 3 requires selected_pulse_spec['can_use'] to be True.")
    filter_enabled = selected_pulse_spec.get("filter_enabled", True)
    selection_mode = selected_pulse_spec.get("selection_mode", "filtered")
    if filter_enabled:
        if selected_pulse_spec["status"] != "valid":
            raise ValueError("Step 3 requires a filtered selected_pulse_spec with status 'valid'.")
        if "filter_passed" in selected_pulse_spec and selected_pulse_spec["filter_passed"] is not True:
            raise ValueError("Step 3 requires filtered selected_pulse_spec['filter_passed'] to be True.")
    elif (
        selection_mode != "direct"
        or selected_pulse_spec["status"] != "direct"
        or selected_pulse_spec.get("filter_passed") is not None
    ):
        raise ValueError(
            "Step 3 requires an unfiltered selected_pulse_spec with direct selection semantics."
        )

    q = selected_pulse_spec["q"]
    if not isinstance(q, str) or not q:
        raise ValueError("selected_pulse_spec['q'] must be a non-empty qubit name.")
    Stark_amp = float(selected_pulse_spec["R_amp"])
    Stark_Du = float(selected_pulse_spec["R_pulse_time"])
    ring_down = float(selected_pulse_spec["ringdown"])
    T_op = float(selected_pulse_spec["T_op"])
    if not np.isfinite(Stark_amp):
        raise ValueError("selected_pulse_spec['R_amp'] must be finite.")
    if not np.isfinite(Stark_Du) or Stark_Du <= 0:
        raise ValueError("selected_pulse_spec['R_pulse_time'] must be finite and positive.")
    if not np.isfinite(ring_down) or ring_down < 0:
        raise ValueError("selected_pulse_spec['ringdown'] must be finite and non-negative.")
    if not np.isfinite(T_op) or T_op <= 0:
        raise ValueError("selected_pulse_spec['T_op'] must be finite and positive.")
    if not np.isclose(Stark_Du + ring_down, T_op, rtol=1e-9, atol=1e-12):
        raise ValueError(
            "selected_pulse_spec is inconsistent: R_pulse_time + ringdown must equal T_op."
        )
    Stark_pulse_type = selected_pulse_spec["pulse_type"]
    Stark_pulse_shape_info = selected_pulse_spec["pulse_shape_info"]
    if not isinstance(Stark_pulse_type, str) or not Stark_pulse_type:
        raise ValueError("selected_pulse_spec['pulse_type'] must be a non-empty string.")
    if not isinstance(Stark_pulse_shape_info, dict):
        raise TypeError("selected_pulse_spec['pulse_shape_info'] must be a dict.")

    return Readout_pulse_shaping(
        Stark_amp=Stark_amp,
        Stark_Du=Stark_Du,
        ring_down=ring_down,
        xyf_LO=xyf_LO,
        xyf_start=xyf_start,
        xyf_end=xyf_end,
        pi_pulse_delay_time=pi_pulse_delay_time,
        n_avg=n_avg,
        delay_step=delay_step,
        delay_points=delay_points,
        f_points=f_points,
        Active_reset=Active_reset,
        Active_reset_buffer_time=Active_reset_buffer_time,
        run=run,
        q=q,
        Save=Save,
        Save_additional_args=Save_additional_args,
        Stark_pulse_type=Stark_pulse_type,
        Stark_pulse_shape_info=Stark_pulse_shape_info,
        selected_pulse_spec=selected_pulse_spec,
    )


def Readout_pulse_shaping(Stark_amp:float,Stark_Du:float,ring_down:float,
                          xyf_LO:float,xyf_start:float=4e9,xyf_end:float=4.2e9,
                          pi_pulse_delay_time:float=None,
                          n_avg:int=1000,delay_step:float|None=None,delay_points:int|None=None,f_points:int=201,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str='',
                          Stark_pulse_type: str | None = None,Stark_pulse_shape_info: dict | None = None,
                          selected_pulse_spec: dict | None = None):
    save_time_info={}
    sche_func= Readout_pulse_shaping_sche
    freq = ManualParameter(name="Frequency")
    pi_pulse_delay = ManualParameter(name="pi_pulse_delay")
    pre_meas_time= Exper_config.XY_data.pi_01_Du[q]*5
    delay_step, delay_points = resolve_readout_pulse_shaping_delay_grid(
        pi_pulse_delay_time,
        delay_step=delay_step,
        delay_points=delay_points,
        pre_meas_time=pre_meas_time,
    )
    f01_samples = np.linspace(xyf_start,xyf_end,f_points)
    delay_samples = np.hstack([np.arange(-pre_meas_time,0,delay_step),np.linspace(0,pi_pulse_delay_time,delay_points)])
    spec_sched_kwargs =dict(pi_pulse_delay= pi_pulse_delay,
                            Stark_amp=Stark_amp,
                            Stark_Du= Stark_Du,
                            ring_down=ring_down,
                            frequencies=freq,
                            q=q,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            Stark_pulse_type=Stark_pulse_type,
                            Stark_pulse_shape_info=Stark_pulse_shape_info,
                            )
    if run:
        hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
        mission_add_kwargs=dict(Stark_amp='%E' %spec_sched_kwargs['Stark_amp'],
                                Stark_Du='%E' %spec_sched_kwargs['Stark_Du'],
                                ring_down='%E' %spec_sched_kwargs['ring_down'],
                                pre_meas_time=pre_meas_time,
                                XY_LO=xyf_LO,
                                Active_reset=Active_reset,
                                Active_reset_buffer_time=Active_reset_buffer_time,
                                Stark_pulse_type=Stark_pulse_type,
                                Stark_pulse_shape_info=Stark_pulse_shape_info,
                                )
        if selected_pulse_spec is not None:
            mission_add_kwargs.update(
                selected_T_op=float(selected_pulse_spec["T_op"]),
                pulse_filter_calibration_source=selected_pulse_spec.get("calibration_source"),
                pulse_filter_calibration_pulse_type=selected_pulse_spec.get("calibration_pulse_type"),
            )
        mission=dict(title="Readout_pulse_shaping",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=2,
                    schedule_info=spec_sched_kwargs,
                    schedule_func=sche_func,
                    first_sweep= freq,
                    second_sweep= pi_pulse_delay,
                    first_samples=f01_samples,
                    second_samples=delay_samples,
                    single_shot=False,
                    n_avg_or_shots=n_avg,
                    real_imag=True,
                    times=1,
                    add_kwargs=mission_add_kwargs,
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
        preview_frequency_count = min(2, f01_samples.size)
        sweep_para1= np.array(f01_samples[:preview_frequency_count])
        sweep_para2= np.array(delay_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['pi_pulse_delay']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
    return None, None, None


# This is the intentional hardware measurement cell. The pulse parameters
# below are supplied exclusively by selected_pulse_spec from Step 2.
pulse_shaping_run = True

# Spectroscopy sweep settings remain explicit experimental choices. The
# schedule defines pi_pulse_delay_time relative to the leading Stark pulse
# start: pi-pulse start = Stark-pulse start + pi_pulse_delay. Use the selected
# operation time so the positive sweep reaches the end of pulse plus ringdown.
pulse_shaping_xyf_LO = 3.2e9
pulse_shaping_xyf_start = 3e9
pulse_shaping_xyf_end = 3.1e9
pulse_shaping_pi_pulse_delay_time = selected_pulse_spec["T_op"]
pulse_shaping_delay_step = 20e-9
pulse_shaping_n_avg = 50
pulse_shaping_f_points = 301
pulse_shaping_Active_reset = True
pulse_shaping_Active_reset_buffer_time = 5e-6
pulse_shaping_Save = True
pulse_shaping_Save_additional_args = "PA_off"

pulse_shaping_delay_step, pulse_shaping_derived_delay_points = resolve_readout_pulse_shaping_delay_grid(
    pulse_shaping_pi_pulse_delay_time,
    delay_step=pulse_shaping_delay_step,
    pre_meas_time=Exper_config.XY_data.pi_01_Du[selected_pulse_spec["q"]]*5,
)

print("Step 3 pulse sent to hardware:")
print("q =", selected_pulse_spec["q"])
print("R_amp =", selected_pulse_spec["R_amp"])
print("pulse type =", selected_pulse_spec["pulse_type"])
print("R_pulse_time [ns] =", selected_pulse_spec["R_pulse_time"]*1e9)
print("ringdown [ns] =", selected_pulse_spec["ringdown"]*1e9)
print("T_op [ns] =", selected_pulse_spec["T_op"]*1e9)
print("Step 3 spectroscopy settings:")
print("xyf_LO =", pulse_shaping_xyf_LO)
print("xyf_start =", pulse_shaping_xyf_start)
print("xyf_end =", pulse_shaping_xyf_end)
print("delay_step [ns] =", pulse_shaping_delay_step*1e9)
print("derived delay_points =", pulse_shaping_derived_delay_points)
print("f_points =", pulse_shaping_f_points)
print("n_avg =", pulse_shaping_n_avg)
print("Active_reset =", pulse_shaping_Active_reset)

Raw_data_rpsh, Process_data_rpsh, id_rpsh = Readout_pulse_shaping_from_selected_pulse_spec(
    selected_pulse_spec,
    xyf_LO=pulse_shaping_xyf_LO,
    xyf_start=pulse_shaping_xyf_start,
    xyf_end=pulse_shaping_xyf_end,
    pi_pulse_delay_time=pulse_shaping_pi_pulse_delay_time,
    n_avg=pulse_shaping_n_avg,
    delay_step=pulse_shaping_delay_step,
    f_points=pulse_shaping_f_points,
    Active_reset=pulse_shaping_Active_reset,
    Active_reset_buffer_time=pulse_shaping_Active_reset_buffer_time,
    run=pulse_shaping_run,
    Save=pulse_shaping_Save,
    Save_additional_args=pulse_shaping_Save_additional_args,
)


#%% Plot data: Readout_pulse_shaping -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
q= Raw_data_rpsh.meas_q
# print(Anal_config.Readout_data.ac_Stark[q]['Smooth_Square'])
P_rescale=False
plot_info=dict(P_rescale=P_rescale, #normalize contrast to population
               Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=0,
               readout_qubit_info=True,
               color_bound=True,
               bound_value=[0,1],
               log_scale=False)

fit_info=dict(Photon_convert=True,
              Ac_info=Anal_config.Readout_data.ac_Stark[q][Exper_config.Readout_data.pulse_type[q]],
              X_eff=Anal_config.Readout_data.ac_Stark[q]['Smooth_Square']['X_eff'])


result_rpsh= Analysis_engine().Readout_pulse_shaping(Raw_data_rpsh,Process_data_rpsh)
Visualize().Readout_pulse_shaping(Raw_data_rpsh,Process_data_rpsh,result_rpsh,fit_info,plot_info,Save_figure,Save_graph_path,id_rpsh)


#%% Step 4: Readout photon validation

# User parameters
Save_figure = True
photon_validation_time_offset=0 # Add pi_01_Du[q]/2 here if the spectroscopy-pulse centre is the desired time reference.

# Validation / execution
required_validation_data=(
    'selected_pulse_spec',
    'selected_pulse_simulation',
    'Raw_data_rpsh',
    'result_rpsh',
)
missing_validation_data=[
    name for name in required_validation_data if name not in globals() or globals()[name] is None
]
if missing_validation_data:
    raise RuntimeError(
        'Step 4 requires the completed Step-2 and Step-3 objects: '
        + ', '.join(missing_validation_data)
    )
if 'calibration_pulse_type' not in selected_pulse_spec:
    raise KeyError('selected_pulse_spec is missing calibration_pulse_type from Step 2.')
photon_validation_q=selected_pulse_spec['q']
photon_validation_calibration_pulse_type=selected_pulse_spec['calibration_pulse_type']
try:
    photon_validation_ac_info=Anal_config.Readout_data.ac_Stark[
        photon_validation_q
    ][photon_validation_calibration_pulse_type]
except KeyError as error:
    raise KeyError(
        'Step 4 requires the stored AC-Stark calibration selected by Step 2: '
        + repr((photon_validation_q, photon_validation_calibration_pulse_type))
    ) from error
photon_validation_time=np.asarray(Raw_data_rpsh.second_samples,dtype=float)+photon_validation_time_offset
photon_validation_experiment=Analysis_engine().Readout_pulse_shaping_photon_number(result_rpsh,
                                                                                      photon_validation_time,
                                                                                      photon_validation_ac_info)
photon_validation=readout_photon_validation_from_selected_pulse(
    selected_pulse_spec,
    selected_pulse_simulation,
    Raw_data_rpsh,
    result_rpsh,
    photon_validation_experiment,
)
photon_validation_result=photon_validation['simulation_result']
Photon_validation_args=photon_validation['photon_simulation_args']
Visualize().Readout_photon_validation(photon_validation_result,
                                      Photon_validation_args,
                                      photon_validation_experiment,
                                      Save_figure,
                                      Save_graph_path,
                                      id_rpsh,
                                      show_constraints=False)
photon_validation_metadata=photon_validation['metadata_validation']
if photon_validation_metadata['unverified_fields']:
    print('Step 4 pulse metadata not independently verified:',
          ', '.join(photon_validation_metadata['unverified_fields']))
else:
    print('Step 4 pulse metadata verified against Raw_data_rpsh.add_kwargs.')
photon_validation_waveform=readout_pulse_waveform_comparison_data(
    photon_validation_result,
    Stark_amp=selected_pulse_spec['R_amp'],
    Stark_Du=selected_pulse_spec['R_pulse_time'],
    actual_pulse_type=selected_pulse_spec['pulse_type'],
    actual_pulse_shape_info=selected_pulse_spec['pulse_shape_info'],
)
Visualize().Readout_photon_validation_waveform(photon_validation_waveform,
                                               Save_figure,
                                               Save_graph_path,
                                               id_rpsh)


#%% QND_fidelity -------------------------------------------------------------------------------------------------------------------------

def QND_fidelity(shots:int,ringdown:float,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Qubit_SS_QND_sche  
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
 

    def exp_dep_sched(exp_type,data,data_save):
        sched_kwargs = dict(q=q,
                            exp_type=exp_type,
                            ringdown=ringdown,
                            Exper_config_input=Exper_config
                            )
        if run:
            mission =  dict(title="QND_fidelity",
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
                            add_kwargs=dict(exp_type=exp_type,
                                            ringdown=ringdown),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=False,default_num_channels=2)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            data[exp_type] = Raw_data
            data_save[exp_type] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        data = {}
        data_save={}
        exp_dep_sched('a',data,data_save)
        exp_dep_sched('b',data,data_save)
        Raw_data=data
        Save_data=data_save
        Process_data=Data_processing().Readout_QND(data)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})

        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data['a'].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None  

        return Raw_data, Process_data, id
    data = {}
    data_save={}
    exp_dep_sched('a',data,data_save)
    exp_dep_sched('b',data,data_save)
    return None,None,None





Raw_data_1Q_QND, Process_data_1Q_QND, id_1Q_QND= QND_fidelity(shots = 20000, 
                                                            ringdown   = 2*1e-6,
                                                            run   = True,
                                                            q     = 'q1',
                                                            Save = True,
                                                            Save_additional_args="PA_off")

#%% Plot data: QND_fidelity -------------------------------------------------------------------------------------------------------------------------
 
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_1Q_QND['a'].meas_q
anal_info=dict(T1=126*1e-6, tau= Exper_config.Readout_data.R_integration[q],
               f01=Exper_config.XY_data.f01[q])
result_1Q_QND= Analysis_engine().QND_fidelity(Process_data_1Q_QND,anal_info)
Visualize().QND_fidelity(Raw_data_1Q_QND,Process_data_1Q_QND,result_1Q_QND,Save_figure,Save_graph_path,id_1Q_QND)


# %%
