#%% 
from Measurement_Master import*
from Save import*

#%%  Cavity_spec -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68f37a947ef03eaf9e02b07e", #!
                                          Database_file_name='FQV1_WJV7Al_2025_1006') #!
Process_data= Data_processing().S_21(Raw_data)
fit_info=dict(target_Ql=3000,electric_delay=None,)

result_cs= Analysis_engine().Cavity_spec(Raw_data,Process_data,fit_info)
Visualize().Cavity_spec(result_cs,None,None,None) 

#%% Cavity_powerDep_spec -------------------------------------------------------------------------------------------------------------------------
para,Analysis_data,Raw_data= Retrieve_exp(file_id="68f387597ef03eaf9e02b088", #!
                                          Database_file_name='FQV1_WJV7Al_2025_1006') #!

Process_data= Data_processing().S_21(Raw_data)
plot_info=dict(data_type= 'Amplitude',
               linecut=0, 
               S21_normalize=True,
               color_bound=True,
               bound_value=[0,1])
fit_info=dict(target_Ql=3000,electric_delay=None)

result_cps= Analysis_engine().Cavity_powerDep_spec(Raw_data,Process_data,fit_info) 
Visualize().Cavity_powerDep_spec(Raw_data,Process_data,result_cps,plot_info,None,None,None) 

#%%  Cavity_FluxDep_spec -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="6880e18d7ce22c4bf35d835c", #!
                                          Database_file_name='FQV1_WJV7_AL_22_bus') #!
Process_data= Data_processing().S_21(Raw_data)

plot_info=dict(data_type= 'Amplitude',
               linecut=0, 
               S21_normalize=True,
               color_bound=True,
               bound_value=[0,1])
fit_info= dict(target_Ql=8000,electric_delay=None,
               Fitting_on=True,
               fit_window_data_index= [[0, 30],[31,-1]],) 
                #! Two fit_windows indicate [[start_index1,end_index1],[start_index2,end_index2]]
                #! The start_index and end_index are the index of the list of "Pass data" 
result_cfs= Analysis_engine().Cavity_FluxDep_spec(Raw_data,Process_data,fit_info)
sweet_Z,sweet_F = Visualize().Cavity_FluxDep_spec(Raw_data,Process_data,result_cfs,fit_info, plot_info,None,None,None) 
  

#%% Single_shot_ref_check -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="69903afffe7f2f60e69c64b0", #!
                                          Database_file_name='FQV1_202602') #!
#6985b608f584adad7e06da61
Process_data= Data_processing().Single_shot_1Q(Raw_data)

q= Raw_data.meas_q
plot_info=dict(linecut=2,
               f01=para['XY_gate']['f01'][q],
                IQ_g=para['Acquisition']['IQ_g'][q],
                IQ_e=para['Acquisition']['IQ_e'][q],
                Reset_time=Raw_data.add_kwargs['Reset_time'],
                R_integration=para['Readout']['R_integration'][q], #!
               Realtime=False,total_exp_time=5.83)
fit_info=dict(IeQe_guess=para['Acquisition']['IQ_e'][q])

result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data,Process_data,fit_info)
Visualize().Single_shot_ref_check(Raw_data,Process_data,result_ssrc, plot_info,None,None,None)

#%% Two_tone_spec -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68f3936c7ef03eaf9e02b096", #!
                                          Database_file_name='FQV1_WJV7Al_2025_1006') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

q= Raw_data.meas_q
P_rescale=False
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale))

result_tts= Analysis_engine().Two_tone_spec(Raw_data,Process_data)
Visualize().Two_tone_spec(Raw_data,Process_data,result_tts, plot_info,None,None,None) 
  

#%%  Zgate_two_tone -------------------------------------------------------------------------------------------------------------------------

Raw_data_collect_zt,Process_data_collect_zt,Analysis_result_collect_zt= [],[],[]

id_collect_zt= ['67700db9699141ae9e150038',
                '67700f77699141ae9e150039',
                '67700ff8699141ae9e15003a'] #!

for id in id_collect_zt:
    para,Analysis_data,Raw_data= Retrieve_exp(file_id=id, 
                                              Database_file_name='NCU_202412') #!
    Raw_data_collect_zt.append(Raw_data)
    Process_data_collect_zt.append(Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g']))


q=Raw_data_collect_zt[0].meas_q
P_rescale=False #!
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               data_idx=0, #!
               linecut=0,  #!
               readout_qubit_info=True, #!
               color_bound=False, #!
               bound_value=[0,1]) #!
fit_info=dict(Ec_given=200*1e6,fit_window_data_index=[0,2]) #!
#fit_windows indicate [start_index,end_index]     
 
for i in range(len(id_collect_zt)):
    result_zt= Analysis_engine().Zgate_Twotone(Raw_data_collect_zt[i],Process_data_collect_zt[i])
    Analysis_result_collect_zt.append(result_zt)
Z_f01_info= Visualize().Zgate_Twotone(Raw_data_collect_zt,Process_data_collect_zt,Analysis_result_collect_zt,fit_info,plot_info,None,None,None)


#%% Rabi -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="6773906a9a8e237ed3e5f8cc", #!
                                          Database_file_name='NCU_202412') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])


q= Raw_data.meas_q
P_rescale=False
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale))
  
result_rabi= Analysis_engine().Rabi(Raw_data,Process_data)
Visualize().Rabi(Raw_data, Process_data,result_rabi, plot_info,None,None,None) 
  
#%%  Ramsey -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="67742ed74cb226d9988b724d", #!
                                          Database_file_name='NCU_202504_Ke') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])
q= Raw_data.meas_q
P_rescale=True
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=10)

result_ramsey= Analysis_engine().Ramsey(Raw_data,Process_data)
Visualize().Ramsey(Raw_data,Process_data,result_ramsey, plot_info,None,None,None) 


#%%  Ramsey_charge_parity -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="69a4c91cd45406aaa7e9916b", #!
                                          Database_file_name='FQV1_202602') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])
q= Raw_data.meas_q
P_rescale=True
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                ng_precise_normalize=False,precise_max_delta_f01=0.235*1e6,
                Realtime=True,total_exp_time=22/60)

result_ramsey= Analysis_engine().Ramsey_charge_parity(Raw_data,Process_data)
Ave_detune= Visualize().Ramsey_charge_parity(Raw_data,Process_data,result_ramsey, plot_info,None,None,None) 

#%%  Ramsey spec -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="677393109a8e237ed3e5f8cd", #!
                                          Database_file_name='NCU_202412') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

P_rescale= False
q= Raw_data.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
fit_info= dict(fit_window_data_index= [[0, 10],[25,40]])         
result_ramseyspec= Analysis_engine().Ramsey_spec(Raw_data,Process_data)
Ramsey_F_fit= Visualize().Ramsey_spec(Raw_data,Process_data,result_ramseyspec, plot_info,fit_info,None,None,None) 

#%%  Zgate_Ramsey -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="", #!
                                          Database_file_name='NCU_202412') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

P_rescale=False
q= Raw_data.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               plot_data_above_threshold=False,
               threshold_low=0,threshold_high=1, #unit: us
               times_idx=0,
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])

result_Zramsey= Analysis_engine().Zgate_Ramsey(Raw_data,Process_data)
Visualize().Zgate_Ramsey(Raw_data,Process_data,result_Zramsey, plot_info,None,None,None) 
     
#%% T1 -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68f396d97ef03eaf9e02b09a", #!
                                          Database_file_name='FQV1_WJV7Al_2025_1006') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

q= Raw_data.meas_q
P_rescale= False     
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=10)
result_t1= Analysis_engine().T1(Raw_data,Process_data)
Visualize().T1(Raw_data, Process_data,result_t1,plot_info,None,None,None)


#%% Z gate T1 -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="67742a8d4cb226d9988b724c", #!
                                          Database_file_name='NCU_202412') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

P_rescale=False
q= Raw_data.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               convert_bias_to_f01=False,
               Z_vs_f01_conversion=Analysis_data['Zq_gate']['Z_vs_f01_conversion'][q],
               plot_data_above_threshold=False,
               threshold_low=0,threshold_high=1, #unit: us
               times_idx=0,
               linecut=0, 
               Realtime=False,total_exp_time=10,
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])

result_zt1= Analysis_engine().Zgate_T1(Raw_data,Process_data)
Visualize().Zgate_T1(Raw_data,Process_data,result_zt1, plot_info,None,None,None)             

#%% Spin echo -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68e0f2cf5c47c3607adab138", #!
                                          Database_file_name='FQV1_alpha_Ta_20251004') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

q= Raw_data.meas_q
P_rescale= False     
plot_info= dict(linecut=0,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=10)
result_t2e= Analysis_engine().Spin_echo(Raw_data,Process_data)
Visualize().Spin_echo(Raw_data, Process_data,result_t2e,plot_info,None,None,None)


#%% Double_pi_amp -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="67f6298051c37a1577778118", #!
                                          Database_file_name='NCU_202504_Ke') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

q= Raw_data.meas_q
P_rescale= True
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               linecut=45, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])     
fit_info= dict(fit_window_data_index= [[0, 20],[60,80]])  

result_dopi= Analysis_engine().Double_pi_amp(Raw_data,Process_data)
Visualize().Double_pi_amp(Raw_data, Process_data,result_dopi,plot_info,fit_info,None,None,None)

#%% Coherence_monitor 1Q --------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="680a9ac69bad084d64dd978a", #!
                                                  Database_file_name='NCU_202504_Ke_round2') #!

q= Raw_data_collect['Thermal'].meas_q
Process_data_th= Data_processing().Single_shot_1Q(Raw_data_collect['Thermal'])
Process_data_t1= Data_processing().Contrast_1Q(Raw_data_collect['T1'],para['Acquisition']['IQ_g'])
Process_data_t2= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'],para['Acquisition']['IQ_g'])
Process_data_collect=dict(Thermal=Process_data_th,
                            T1=Process_data_t1,
                            Ramsey=Process_data_t2)
Raw_data_coh_mo, Process_data_coh_mo= Raw_data_collect, Process_data_collect

P_rescale=False #!

plot_info= dict(linecut=0,
                f01=para['XY_gate']['f01'][q],
                Reset_time=Raw_data_coh_mo['Thermal'].add_kwargs['Reset_time'], #! Only use in thermal detect
                R_integration=para['Readout']['R_integration'][q],
                IQ_g=para['Acquisition']['IQ_g'][q],   #! Only use in thermal detect
                IQ_e=para['Acquisition']['IQ_e'][q],   #! Only use in thermal detect
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=1) 

fit_info=dict(IeQe_guess=para['Acquisition']['IQ_e'][q]) #! Only use in thermal detect

result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data_coh_mo['Thermal'],Process_data_coh_mo['Thermal'],fit_info)
T1_s= Visualize().Single_shot_ref_check(Raw_data_coh_mo['Thermal'],Process_data_coh_mo['Thermal'],result_ssrc, plot_info,None,None,None)

result_t1= Analysis_engine().T1(Raw_data_coh_mo['T1'],Process_data_coh_mo['T1'])
Visualize().T1(Raw_data_coh_mo['T1'], Process_data_coh_mo['T1'],result_t1,plot_info,None,None,None)
    
result_ramsey= Analysis_engine().Ramsey(Raw_data_coh_mo['Ramsey'],Process_data_coh_mo['Ramsey'])
Visualize().Ramsey(Raw_data_coh_mo['Ramsey'],Process_data_coh_mo['Ramsey'],result_ramsey, plot_info,None,None,None) 

result_combined= dict(Thermal=result_ssrc,
                        T1=result_t1,
                        Ramsey=result_ramsey,
                        T1_s=T1_s)
Visualize().Coherence_monitor(result_combined, plot_info,None,None,None)

#%% Coherence_monitor 2Q --------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="679f62f741b9be70db1b9978", #!
                                                  Database_file_name='AS_remote_202501') #!

meas_q= list(Raw_data_collect['Thermal'].keys())
Process_data_th_1= Data_processing().Single_shot_2Q(Raw_data_collect['Thermal'][meas_q[0]])
Process_data_th_2= Data_processing().Single_shot_2Q(Raw_data_collect['Thermal'][meas_q[1]])
Process_data_t1_1= Data_processing().Contrast_1Q(Raw_data_collect['T1'][meas_q[0]],para['Acquisition']['IQ_g'])
Process_data_t2_1= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'][meas_q[0]],para['Acquisition']['IQ_g'])
Process_data_t1_2= Data_processing().Contrast_1Q(Raw_data_collect['T1'][meas_q[1]],para['Acquisition']['IQ_g'])
Process_data_t2_2= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'][meas_q[1]],para['Acquisition']['IQ_g'])
Process_data_collect=dict(Thermal={meas_q[0]:Process_data_th_1,meas_q[1]:Process_data_th_2},
                          T1={meas_q[0]:Process_data_t1_1,meas_q[1]:Process_data_t1_2},
                          Ramsey={meas_q[0]:Process_data_t2_1,meas_q[1]:Process_data_t2_2})
Raw_data_coh_mo_2Q, Process_data_coh_mo_2Q= Raw_data_collect, Process_data_collect

P_rescale=True #!

result_combined={}
for q in meas_q:
    plot_info= dict(linecut=0,
                    f01=para['XY_gate']['f01'][q],
                    Reset_time=Raw_data_coh_mo_2Q['Thermal'][q].add_kwargs['Reset_time'], #! Only use in thermal detect
                    R_integration=para['Readout']['R_integration'][q], #! Only use in thermal detect
                    IQ_g=para['Acquisition']['IQ_g'][q],   #! Only use in thermal detect
                    IQ_e=para['Acquisition']['IQ_e'][q],   #! Only use in thermal detect
                    P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                    Realtime=True,total_exp_time=35/60) 
    fit_info=dict(IeQe_guess=para['Acquisition']['IQ_e'][q]) #! Only use in thermal detect

    result_ssrc= Analysis_engine().Single_shot_ref_check(Raw_data_coh_mo_2Q['Thermal'][q],Process_data_coh_mo_2Q['Thermal'][q],fit_info)
    result_t1= Analysis_engine().T1(Raw_data_coh_mo_2Q['T1'][q],Process_data_coh_mo_2Q['T1'][q])
    result_ramsey= Analysis_engine().Ramsey(Raw_data_coh_mo_2Q['Ramsey'][q],Process_data_coh_mo_2Q['Ramsey'][q])
    
    T1_s= Visualize().Single_shot_ref_check(Raw_data_coh_mo_2Q['Thermal'][q],Process_data_coh_mo_2Q['Thermal'][q],result_ssrc, plot_info,None,None,None)
    Visualize().T1(Raw_data_coh_mo_2Q['T1'][q], Process_data_coh_mo_2Q['T1'][q],result_t1,plot_info,None,None,None)
    Visualize().Ramsey(Raw_data_coh_mo_2Q['Ramsey'][q],Process_data_coh_mo_2Q['Ramsey'][q],result_ramsey, plot_info,None,None,None) 

    result_combined[q]= dict(Thermal=result_ssrc,
                                T1=result_t1,
                                Ramsey=result_ramsey,
                                T1_s=T1_s)
    Visualize().Coherence_monitor(result_combined[q], plot_info,None,None,None)

plot_info_2Q= dict(f01=para['XY_gate']['f01'], #! Fill the full pack of f01
                    Realtime=False,total_exp_time=4)
Visualize().Coherence_monitor_2Q(result_combined, plot_info_2Q,None,None,None)


#%% Charge_parity_switching_monitor --------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_groups= Retrieve_exp(file_id="6987e94af584adad7e06dc35", #!
                                                  Database_file_name='FQV1_202602') #!
# para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="696ff7c9a9983b470be0a1cc", #!
#                                                   Database_file_name='FQV1_202601') #!

Raw_data_t2_list = Raw_data_groups[0]
Raw_data_cp_list = Raw_data_groups[1]
mission_t2_for_retr = Raw_data_groups[2]
mission_cp_for_retr = Raw_data_groups[3]
Save_data_t2 = Measurement_Save(mission_t2_for_retr[0], Raw_data_t2_list)
Save_data_cp = Measurement_Save(mission_cp_for_retr[0], Raw_data_cp_list)
    
Raw_data_collect = {
    'Charge_parity': Save_data_cp,
    'Ramsey': Save_data_t2,
}
q= Raw_data_collect['Charge_parity'].meas_q
Process_data_cp= Data_processing().Charge_parity_map_M1M2(Raw_data_collect['Charge_parity'])
Process_data_t2= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'],para['Acquisition']['IQ_g'])
Process_data_collect=dict(Charge_parity=Process_data_cp,
                                Ramsey=Process_data_t2)
Raw_data_ch_mo_r, Process_data_ch_mo_r= Raw_data_collect, Process_data_collect
P_rescale=False #!

#%%
anal_info= dict(f01=para['XY_gate']['f01'][q],
                pi_01_Du=para['XY_gate']['pi_01_Du'][q],
                R_integration=para['Readout']['R_integration'][q], 
                IQ_g=para['Acquisition']['IQ_g'][q],  
                IQ_e=para['Acquisition']['IQ_e'][q],  
                IQ_f=para['Acquisition']['IQ_f'][q],  
                IQ_d=para['Acquisition']['IQ_d'][q],
                analysis_cloud_number=2,
                precise_max_delta_f01=0.0286*1e6,
                Delta_ng_thres=0.02,
                min_ng_thres=0,
                max_ng_thres=0.25,
                HMM_analysis_on=True,
                )
plot_info= dict(linecut=30,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=(3+1/6)/60) 

#result_ramsey_ch_mo_r= Analysis_engine().Ramsey(Raw_data_ch_mo_r['Ramsey'],Process_data_ch_mo_r['Ramsey'])
#result_cps_ch_mo_r= Analysis_engine().Charge_parity_switching(Process_data_ch_mo_r['Charge_parity'],anal_info)
Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ch_mo_r['Ramsey'],Process_data_ch_mo_r['Ramsey'],result_ramsey_ch_mo_r, plot_info,None,None,None) 
#Visualize().Charge_parity_switching(Raw_data_ch_mo_r['Charge_parity'],Process_data_ch_mo_r['Charge_parity'],result_cps_ch_mo_r,result_ramsey_ch_mo_r, anal_info, plot_info,None,None,None)


#%% Charge_parity_switching_monitor 2Q --------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="67d65ed255a70dbb2ecb24ad", #!
                                                  Database_file_name='AS_remote_202503_full_Al_sample') #!

meas_q= list(Raw_data_collect['Charge_parity'].keys())
Process_data_cp_Q1=Data_processing().Single_shot_2Q(Raw_data_collect['Charge_parity'][meas_q[0]])
Process_data_cp_Q2=Data_processing().Single_shot_2Q(Raw_data_collect['Charge_parity'][meas_q[1]])
Process_data_t2_Q1= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'][meas_q[0]],para['Acquisition']['IQ_g'])
Process_data_t2_Q2= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'][meas_q[1]],para['Acquisition']['IQ_g'])

Process_data_collect=dict(Charge_parity={meas_q[0]:Process_data_cp_Q1,meas_q[1]:Process_data_cp_Q2},
                          Ramsey={meas_q[0]:Process_data_t2_Q1,meas_q[1]:Process_data_t2_Q2})
Raw_data_ch_mo_2Q, Process_data_ch_mo_2Q= Raw_data_collect, Process_data_collect

P_rescale=False #!

result_combined= dict(Ramsey={},Charge_parity={})


radiator_info= dict(radiator_turn_on=True,
                    radiator_current_mA_array=[0,1,3,5,7], #unit: mA
                    mixing_plate_T_on=True,
                    mixing_plate_T_K_array=[0,1,3,5,7], #unit: K
                    mixing_plate_collect_time_range=[1,3], #[start,end]  unit: hours
                    )


for q in meas_q:

    anal_info= dict(f01=para['XY_gate']['f01'][q],
                    pi_01_Du=para['XY_gate']['pi_01_Du'][q],
                    R_integration=para['Readout']['R_integration'][q], 
                    IQ_g=para['Acquisition']['IQ_g'][q],  
                    IQ_e=para['Acquisition']['IQ_e'][q],  
                    IQ_f=para['Acquisition']['IQ_f'][q],  
                    IQ_d=para['Acquisition']['IQ_d'][q],
                    analysis_cloud_number=2,
                    Delta_f01_thres=0.01*1e6,
                    ) 
    plot_info= dict(linecut=20,
                    P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                    Realtime=True,total_exp_time=160/60) 

    result_ramsey_ch_mo_2Q= Analysis_engine().Ramsey(Raw_data_ch_mo_2Q['Ramsey'][q],Process_data_ch_mo_2Q['Ramsey'][q])
    result_cps_ch_mo_2Q= Analysis_engine().Charge_parity_switching(Process_data_ch_mo_2Q['Charge_parity'][q],anal_info)
    Visualize().Ramsey_charge_parity_f01_bar(Raw_data_ch_mo_2Q['Ramsey'][q],Process_data_ch_mo_2Q['Ramsey'][q],result_ramsey_ch_mo_2Q, plot_info,None,None,None) 

    result_combined['Ramsey'][q]= result_ramsey_ch_mo_2Q
    result_combined['Charge_parity'][q]= result_cps_ch_mo_2Q

Visualize().Charge_parity_switching_2Q(meas_q,Raw_data_ch_mo_2Q['Charge_parity'],Process_data_ch_mo_2Q['Charge_parity'],result_combined['Charge_parity'],result_combined['Ramsey'], anal_info, plot_info,None,None,None)



#%% Qubit_state_avg_timetrace -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="", #!
                                                  Database_file_name='NCU_202412') #!

Process_data= Data_processing().Qubit_state_trace_1Q(Raw_data_collect)

q= Raw_data_collect['g'].meas_q
anal_info= dict(Digital_down_convert_IF=np.abs(para['Readout']['LO'][q]-para['Readout']['R_F'][q]),
                trace_recordlength=Raw_data_collect['g'].add_kwargs['trace_recordlength'])

result_1Qt= Analysis_engine().Dummy(Raw_data_collect,Process_data)
Visualize().Qubit_state_Avgtimetrace(Raw_data_collect,Process_data,result_1Qt,anal_info,None,None,None)


#%% Qubit_state_single_shot -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="699871ecd45406aaa7e98b27", #!
                                                  Database_file_name='FQV1_202602') #!

q= Raw_data_collect['g'].meas_q
anal_info=dict(T1=62.07*1e-6, tau= para['Readout']['R_integration'][q], #!
               Reset_time=para['Reset_time'],
               analysis_cloud_number=2,
               IQf_guess=[0.5*1e-3,-1*1e-3],
               IQd_guess=[0.5*1e-3,-1.5*1e-3],
               f01=para['XY_gate']['f01'][q])
Process_data_1Qss= Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect)
result_1Qss= Analysis_engine().Qubit_state_single_shot_1Q(Process_data_1Qss,anal_info)
Visualize().Qubit_state_single_shot_1Q(Raw_data_collect,Process_data_1Qss,result_1Qss,anal_info,None,None,None)


#%% Readout_F_amp_full_optimization -------------------------------------------------------------------------------------------------------------------------
para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="67f80b7ecf8de3c9052f6adf", #!
                                                  Database_file_name='NCU_202504_Ke')  #!


q= Raw_data_collect['g'].meas_q

Process_data_collect= Data_processing().Qubit_state_single_shot_1Q_map(Raw_data_collect)

anal_info=dict(T1=40*1e-6, tau= para['Readout']['R_integration'][q], 
               f01=para['XY_gate']['f01'][q])
fit_info=dict(target_Ql=100000,electric_delay=None, # if electric_delay != None => electric_delay is fixed by given value when fitting
              f_bare_given=4.8067*1e9,fit_amp_index=[0,-1]) # indicate the amplitude fitting range (index) 
plot_info=dict(linecut_p=5, 
               linecut_f=20,
               plot_amp_index=[0,-1]) # indicate the amplitude range (index) of 
                                      # readout frequency vs amplitude map

#result_R_full_opt= Analysis_engine().Readout_amp_F_optimization_1Q(Raw_data_collect,Process_data_collect,anal_info)
f_bare_info= Visualize().Readout_amp_F_optimization_1Q(Raw_data_collect,Process_data_collect,result_R_full_opt,plot_info,fit_info,None,None,None)




#%% Readout_amp_optimization -------------------------------------------------------------------------------------------------------------------------
para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="680cce0567a6961fa897c185", #!
                                                  Database_file_name='NCU_202504_Ke_round2')  #!
q= Raw_data_collect[0]['g'].meas_q 
anal_info=dict(T1=15*1e-6, tau= para['Readout']['R_integration'][q], #!
               f01=para['XY_gate']['f01'][q],
               fixed_sigma_on=True,
               fixed_sigma_value=0.00241862,
               ) #!
plot_info=dict(linecut=5) #!

points= len(Raw_data_collect[0]['g'].first_samples)
Process_data_collect= []
for i in range(points):
    Process_data_collect.append(Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect[i]))

result_R_amp_opt= Analysis_engine().Readout_amp_optimization_1Q(Raw_data_collect,Process_data_collect,anal_info)
Visualize().Readout_amp_optimization_1Q(Raw_data_collect,Process_data_collect,result_R_amp_opt,plot_info,None,None,None)


#%% Readout_inte_optimization -------------------------------------------------------------------------------------------------------------------------
para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="680c744467a6961fa897c15f", #!
                                                  Database_file_name='NCU_202504_Ke_round2')  #!
q= Raw_data_collect[0]['g'].meas_q 
anal_info=dict(T1=15*1e-6, tau= para['Readout']['R_integration'][q], #!
               f01=para['XY_gate']['f01'][q]) #!
plot_info=dict(linecut=18,Target_Fs_value=0.99) #! 

points= len(Raw_data_collect[0]['g'].first_samples)
Process_data_collect= []
for i in range(points):
    Process_data_collect.append(Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect[i]))

result_R_inte_opt= Analysis_engine().Readout_inte_optimization_1Q(Raw_data_collect,Process_data_collect,anal_info)
linecut,tau= Visualize().Readout_inte_optimization_1Q(Raw_data_collect,Process_data_collect,result_R_inte_opt,plot_info,None,None,None)

#%% Three_states_single_shot -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="67c782acadda6ebe63550a86", #!
                                                  Database_file_name='AS_remote_202503') #!

q= Raw_data_collect['g'].meas_q
anal_info=dict(T1=15*1e-6, tau= para['Readout']['R_integration'][q], #!
               Reset_time=para['Reset_time'],
               analysis_cloud_number=4,
               IQf_guess=[9*1e-3,-0.5*1e-3],
               IQd_guess=[13*1e-3,-8*1e-3],
               f01=para['XY_gate']['f01'][q])
Process_data_1Qss_t= Data_processing().Three_states_single_shot_1Q(Raw_data_collect)
result_1Qss_t= Analysis_engine().Three_states_single_shot(Process_data_1Qss_t,anal_info)
Visualize().Three_states_single_shot(Raw_data_collect,Process_data_1Qss_t,result_1Qss_t,anal_info,None,None,None)



#%% Ac_stark_shift -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68789910ec780cdd4e355787", #!
                                          Database_file_name='5Q4C_0612_5') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])

q= Raw_data.meas_q
P_rescale= True
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               linecut=0, 
               readout_qubit_info=True,
               color_bound=True,
               bound_value=[0,1])      

fit_info=dict(fit_window_data_index=[0,21],
              given_factors=dict(kc=1.43*1e6,
                                 ki=0.074*1e6,
                                 g= 91.3*1e6,
                                 X_eff=1.3709*1e6,
                                 f_bare=5.991*1e9,
                                 f_eff_bare=5.99625*1e9,
                                 R_F=para['Readout']['R_F'][q]),
                                 target_average_photon_number=10, #! Use it to predict the wiring attenuation     
                                 ro_output_att=para['Readout']['output_att'][q]) 


result= Analysis_engine().Ac_stark_shift(Raw_data,Process_data)
Ac_info= Visualize().Ac_stark_shift(Raw_data,Process_data,result,fit_info,plot_info,None,None,None)


#%% Flux_crosstalk_two_tone -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="6893f7cf10b1d06b1d0579ea", #!
                                          Database_file_name='FQ_20250807') #!

Process_data= Data_processing().Contrast_1Q(Raw_data,para['Acquisition']['IQ_g'])


P_rescale=False
q= Raw_data.meas_q
fit_info=dict(fit_window_data_index = [10,-1])
plot_info= dict(P_rescale=P_rescale,
                Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                linecut=0, 
                readout_qubit_info=True,
                color_bound=False,
                bound_value=[0,1])
  

result= Analysis_engine().Flux_crosstalk_two_tone(Raw_data,Process_data,fit_info)
flux_crosstalk_info= Visualize().Flux_crosstalk_two_tone(Raw_data,Process_data,result,plot_info,None,None,None) 


#%% Cryoscpe_without_correction -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68ad26ea962c65e1bb22aa21", #!
                                          Database_file_name='5Q4C_0822') #!

Process_data= {}
for i in Raw_data.keys():   
    Process_data[i]= Data_processing().Contrast_1Q(Raw_data[i],para['Acquisition']['IQ_g'])


P_rescale=True
fit_info=dict(fit_window_data_index = [10,-1])
plot_info= dict(P_rescale=P_rescale,
                Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                linecut=0, 
                readout_qubit_info=True,
                color_bound=False,
                bound_value=[0,1])
  



q= Raw_data['X_pi_2'].meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               times_idx=0)
anal_info=dict(n_exp=1)      
result= Analysis_engine().Dummy(Raw_data,Process_data)
cryo_info_wo_c= Visualize().Cryoscpe(Raw_data,Process_data,result,plot_info,anal_info,None,None,None) 

#%% Cryoscpe_with_correction -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data= Retrieve_exp(file_id="68ad27e6962c65e1bb22aa22", #!
                                          Database_file_name='5Q4C_0822') #!

Process_data= {}
for i in Raw_data.keys():   
    Process_data[i]= Data_processing().Contrast_1Q(Raw_data[i],para['Acquisition']['IQ_g'])


P_rescale=True
fit_info=dict(fit_window_data_index = [10,-1])
plot_info= dict(P_rescale=P_rescale,
                Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                linecut=0, 
                readout_qubit_info=True,
                color_bound=False,
                bound_value=[0,1])
  



q= Raw_data['X_pi_2'].meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
               times_idx=0)
anal_info=dict(n_exp=1)      
result= Analysis_engine().Dummy(Raw_data,Process_data)
cryo_info_w_c= Visualize().Cryoscpe(Raw_data,Process_data,result,plot_info,anal_info,None,None,None) 
        
#%% Cryoscpe_comparison -------------------------------------------------------------------------------------------------------------------------
Visualize().Cryoscpe_combined(cryo_info_wo_c,cryo_info_w_c)


#%% Correlation_charge_parity_switching_monitor -------------------------------------------------------------------------------------------------------------------------

para,Analysis_data,Raw_data_collect= Retrieve_exp(file_id="68e29dac888022726c521ee3", #!
                                                  Database_file_name='FQV1_alpha_Ta_20251004') #!

Process_data_cp=Data_processing().Correlation_charge_parity_map(Raw_data_collect['Charge_parity'])
Process_data_t2= Data_processing().Contrast_1Q(Raw_data_collect['Ramsey'],para['Acquisition']['IQ_g'])
Process_data_collect={}
Process_data_collect.update(dict(Charge_parity=Process_data_cp,
                                Ramsey=Process_data_t2))
#%%
P_rescale=False

q= Raw_data_collect['Charge_parity'].meas_q


anal_info= dict(f01=para['XY_gate']['f01'][q],
                pi_01_Du=para['XY_gate']['pi_01_Du'][q],
                R_integration=para['Readout']['R_integration'][q], 
                IQ_g=para['Acquisition']['IQ_g'][q],  
                IQ_e=para['Acquisition']['IQ_e'][q], 
                Delta_f01_thres=0.02*1e6,
                central_deviation_thres=2*0.0001688638,
                sigma=0.0001688638,
                ini_rates_guess=np.array([1/70,1/0.153,1/6,1/40,1/2.5,1/8])*1e3,
                rate_lower_bound=np.array([0,0,0,0,0,0])*1e3,
                rate_upper_bound=np.array([1/40,1/0.1,1/5,1/35,1/2,1/5])*1e3,
                error_lower_bound=[0.001,0.02,0.02,0.0001,0.005,0.05],
                ini_err_guess=[0.008,0.12,0.08,0.0025,0.02,0.15],
                error_upper_bound=[0.01,0.15,0.1,0.005,0.05,0.15],
                ) 
#initial_states=[('e','0'),('e','1'),('o','0'),('o','1')]
#Gee01,Gee10,Geo00,Geo01,Geo10,Geo11
#Eee01,Eee10,Eeo00,Eeo01,Eeo10,Eeo11
plot_info= dict(linecut=0,
                freeDu_idx=1,
                times_idx=3,
                P_rescale=P_rescale,Dis=D_two_states(para['Acquisition']['IQ_g'][q],para['Acquisition']['IQ_e'][q],P_rescale),
                Realtime=False,total_exp_time=31/60) 


#result_ramsey_ccp_mo= Analysis_engine().Ramsey(Raw_data_collect['Ramsey'],Process_data_collect['Ramsey'])
#result_cps_ccp_mo= Analysis_engine().Correlation_charge_parity_switching(Raw_data_collect['Charge_parity'],Process_data_collect['Charge_parity'],anal_info)
#Visualize().Ramsey_charge_parity_f01_bar(Raw_data_collect['Ramsey'],Process_data_collect['Ramsey'],result_ramsey_ccp_mo, plot_info,None,None,None) 
Visualize().Correlation_charge_parity_switching(Raw_data_collect['Charge_parity'],Process_data_collect['Charge_parity'],result_cps_ccp_mo,result_ramsey_ccp_mo, anal_info, plot_info,None,None,None)


# %%
