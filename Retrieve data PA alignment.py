
#%% 
from Measurement_Master import*
from Save import*

#%% PA on/off single shot --------------------------------------------------------------------------------------------


para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=False, #!
                                                              file_id="6773d8da9a8e237ed3e5f8e4", #!
                                                              Database_file_name='NCU_202412') #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=False,#!
                                                           file_id="6773d9459a8e237ed3e5f8e5", #!
                                                           Database_file_name='NCU_202412') #!

q= Raw_data_collect_off['g'].meas_q
anal_info=dict(T1=15*1e-6, tau= para_off['Readout']['R_integration'][q], #!
               Reset_time=para_off['Reset_time']
               f01=para_off['XY_gate']['f01'][q],
                IQf_guess=[7*1e-3,-1.5*1e-3],
               IQd_guess=[12*1e-3,-6*1e-3],
               analysis_cloud_number = 4)

 
Process_data_1Qss_off= Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect_off)
result_1Qss_off= Analysis_engine().Qubit_state_single_shot_1Q(Process_data_1Qss_off,anal_info)
Visualize().Qubit_state_single_shot_1Q(Raw_data_collect_off,Process_data_1Qss_off,result_1Qss_off,None,None,None)

Process_data_1Qss_on= Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect_on)
result_1Qss_on= Analysis_engine().Qubit_state_single_shot_1Q(Process_data_1Qss_on,anal_info)
Visualize().Qubit_state_single_shot_1Q(Raw_data_collect_on,Process_data_1Qss_on,result_1Qss_on,None,None,None)

PA_alignment_qubit_state_single_shot_plot(Process_data_1Qss_off, Process_data_1Qss_on,result_1Qss_off,result_1Qss_on)   




#%%  PA on/off T1 comparison --------------------------------------------------------------------------------------------

para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=False, #!
                                                              file_id="67bd8a6befe16b26b22f7c32", #!
                                                              Database_file_name='AS_remote_202503') #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=False, #!
                                                           file_id="67ca1594cbc35f5aa9903291", #!
                                                           Database_file_name='AS_remote_202503') #!

        
q= Raw_data_collect_off.meas_q
P_rescale= False #!
Dis_collect=[D_two_states(para_off['Acquisition']['IQ_g'][q],para_off['Acquisition']['IQ_e'][q],P_rescale),  
             D_two_states(para_on['Acquisition']['IQ_g'][q],para_on['Acquisition']['IQ_e'][q],P_rescale)]    
plot_info_off= dict(linecut=0, #!
                    P_rescale=P_rescale,Dis=Dis_collect[0], #!
                    Realtime=False,total_exp_time=10) #!
plot_info_on= dict(linecut=30, #!
                   P_rescale=P_rescale,Dis=Dis_collect[1], #!
                   Realtime=False,total_exp_time=10) #!

Process_data_t1_off= Data_processing().Contrast_1Q(Raw_data_collect_off,para_off['Acquisition']['IQ_g'])
result_t1_off= Analysis_engine().T1(Raw_data_collect_off,Process_data_t1_off)
Visualize().T1(Raw_data_collect_off, Process_data_t1_off,result_t1_off,plot_info_off,None,None,None)        
    
Process_data_t1_on= Data_processing().Contrast_1Q(Raw_data_collect_on,para_on['Acquisition']['IQ_g'])
result_t1_on= Analysis_engine().T1(Raw_data_collect_on,Process_data_t1_on)
Visualize().T1(Raw_data_collect_on, Process_data_t1_on,result_t1_on,plot_info_on,None,None,None)      
T1_comparison_with_PA(result_t1_off['data_fit'][plot_info_off['linecut']],result_t1_on['data_fit'][plot_info_on['linecut']],P_rescale=P_rescale,Dis=Dis_collect)    
Two_hist_plot(result_t1_off['T1_us'],result_t1_on['T1_us'],r"$T_{1}\  [\mu$s]",'PA off','PA on')


#%%  PA on/off T2 comparison --------------------------------------------------------------------------------------------

para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=False, #!
                                                              file_id="67ca63e1adf9e40c6656f212", #!
                                                              Database_file_name='AS_remote_202503') #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=False, #!
                                                           file_id="67ca13afcbc35f5aa9903290", #!
                                                           Database_file_name='AS_remote_202503') #!

        
q= Raw_data_collect_off.meas_q
P_rescale= False #!
Dis_collect=[D_two_states(para_off['Acquisition']['IQ_g'][q],para_off['Acquisition']['IQ_e'][q],P_rescale),  
             D_two_states(para_on['Acquisition']['IQ_g'][q],para_on['Acquisition']['IQ_e'][q],P_rescale)]    
plot_info_off= dict(linecut=0, #!
                    P_rescale=P_rescale,Dis=Dis_collect[0], #!
                    Realtime=False,total_exp_time=10) #!
plot_info_on= dict(linecut=30, #!
                   P_rescale=P_rescale,Dis=Dis_collect[1], #!
                   Realtime=False,total_exp_time=10) #!

Process_data_ramsey_off= Data_processing().Contrast_1Q(Raw_data_collect_off,para_off['Acquisition']['IQ_g'])
result_ramsey_off= Analysis_engine().Ramsey(Raw_data_collect_off,Process_data_ramsey_off)
Visualize().Ramsey(Raw_data_collect_off, Process_data_ramsey_off,result_ramsey_off,plot_info_off,None,None,None)        
    
Process_data_ramsey_on= Data_processing().Contrast_1Q(Raw_data_collect_on,para_on['Acquisition']['IQ_g'])
result_ramsey_on= Analysis_engine().Ramsey(Raw_data_collect_on,Process_data_ramsey_on)
Visualize().Ramsey(Raw_data_collect_on, Process_data_ramsey_on,result_ramsey_on,plot_info_on,None,None,None)         
Two_hist_plot(result_ramsey_off['T2_us'],result_ramsey_on['T2_us'],r"$T_{2}\  [\mu$s]",'PA off','PA on')

#%%  PA on/off T2 comparison (charge parity monitor)--------------------------------------------------------------------------------------------

para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=True, #!
                                                              file_id="67c3a372c38b1ce57bb92fc2", #!
                                                              Database_file_name='AS_remote_202503') #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=True, #!
                                                           file_id="67c9910d7de6a8288863d0c1", #!
                                                           Database_file_name='AS_remote_202503') #!

        
q= Raw_data_collect_off['Ramsey'].meas_q
P_rescale= False #!
Dis_collect=[D_two_states(para_off['Acquisition']['IQ_g'][q],para_off['Acquisition']['IQ_e'][q],P_rescale),  
             D_two_states(para_on['Acquisition']['IQ_g'][q],para_on['Acquisition']['IQ_e'][q],P_rescale)]    
plot_info_off= dict(linecut=0, #!
                    P_rescale=P_rescale,Dis=Dis_collect[0], #!
                    Realtime=False,total_exp_time=10) #!
plot_info_on= dict(linecut=30, #!
                   P_rescale=P_rescale,Dis=Dis_collect[1], #!
                   Realtime=False,total_exp_time=10) #!

Process_data_ramsey_off= Data_processing().Contrast_1Q(Raw_data_collect_off['Ramsey'],para_off['Acquisition']['IQ_g'])
result_ramsey_off= Analysis_engine().Ramsey(Raw_data_collect_off['Ramsey'],Process_data_ramsey_off)
Visualize().Ramsey(Raw_data_collect_off['Ramsey'], Process_data_ramsey_off,result_ramsey_off,plot_info_off,None,None,None)        
    
Process_data_ramsey_on= Data_processing().Contrast_1Q(Raw_data_collect_on['Ramsey'],para_on['Acquisition']['IQ_g'])
result_ramsey_on= Analysis_engine().Ramsey(Raw_data_collect_on['Ramsey'],Process_data_ramsey_on)
Visualize().Ramsey(Raw_data_collect_on['Ramsey'], Process_data_ramsey_on,result_ramsey_on,plot_info_on,None,None,None)         
Two_hist_plot(result_ramsey_off['T2_us'],result_ramsey_on['T2_us'],r"$T_{2}\  [\mu$s]",'PA off','PA on')

#%%  PA on/off Thermal population comparison --------------------------------------------------------------------------------------------

para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=True, #!
                                                              file_id="67752e064cb226d9988b728b", #!
                                                              Database_file_name='NCU_202412') #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=True, #!
                                                           file_id="6774a9784cb226d9988b7254", #!
                                                           Database_file_name='NCU_202412') #!

 
q= Raw_data_collect_off.meas_q

plot_info_off= dict(linecut=0,f01=para_off['XY_gate']['f01'][q],
                    IQ_g=para_off['Acquisition']['IQ_g'][q],  
                    IQ_e=para_off['Acquisition']['IQ_e'][q],   
                    Reset_time=para_off['Reset_time'],
                    Realtime=True,total_exp_time=5.83) #!
plot_info_on= dict(linecut=0,f01=para_on['XY_gate']['f01'][q],
                    IQ_g=para_on['Acquisition']['IQ_g'][q],  
                    IQ_e=para_on['Acquisition']['IQ_e'][q],   
                    Reset_time=para_on['Reset_time'],
                    Realtime=True,total_exp_time=5.83) #!

fit_info_off=dict(IeQe_guess=para_off['Acquisition']['IQ_e'][q]) 
fit_info_on=dict(IeQe_guess=para_on['Acquisition']['IQ_e'][q]) 

         
Process_data_ssrc_off= Data_processing().Single_shot_1Q(Raw_data_collect_off)
result_ssrc_off= Analysis_engine().Single_shot_ref_check(Raw_data_collect_off,Process_data_ssrc_off,fit_info_off)
Visualize().Single_shot_ref_check(Raw_data_collect_off, Process_data_ssrc_off,result_ssrc_off,plot_info_off,None,None,None)        
  
Process_data_ssrc_on= Data_processing().Single_shot_1Q(Raw_data_collect_on)
result_ssrc_on= Analysis_engine().Single_shot_ref_check(Raw_data_collect_on,Process_data_ssrc_on,fit_info_on)
Visualize().Single_shot_ref_check(Raw_data_collect_on, Process_data_ssrc_on,result_ssrc_on,plot_info_on,None,None,None) 

Two_P_th_hist_plot(result_ssrc_off['Thermal_P'],result_ssrc_on['Thermal_P'],'PA off','PA on',para_off['XY_gate']['f01'][q])


#%% PA on/off readout integration plot --------------------------------------------------------------------------------------------

para_off,Analysis_data_off,Raw_data_collect_off= Retrieve_exp(Read_divided_file=True, #!
                                                              file_id="6773e0ad9a8e237ed3e5f8e6", #!
                                                              Database_file_name='NCU_202412')  #!
para_on,Analysis_data_on,Raw_data_collect_on= Retrieve_exp(Read_divided_file=True,    #!
                                                           file_id="6773e8139a8e237ed3e5f8ea", #!
                                                           Database_file_name='NCU_202412')  #!

q= Raw_data_collect_off[0]['g'].meas_q 
anal_info=dict(T1=15*1e-6, tau= para_off['Readout']['R_integration'][q], #!
               f01=para_off['XY_gate']['f01'][q]) #!
plot_info_off=dict(linecut=33,Target_Fs_value=0.999) #! 
plot_info_on=dict(linecut=21,Target_Fs_value=0.999) #!

points= len(Raw_data_collect_off[0]['g'].first_samples)
Process_data_collect_off,Process_data_collect_on=[],[]
for i in range(points):
    Process_data_collect_off.append(Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect_off[i]))
    Process_data_collect_on.append(Data_processing().Qubit_state_single_shot_1Q(Raw_data_collect_on[i]))


result_R_inte_opt_off= Analysis_engine().Readout_inte_optimization_1Q(Raw_data_collect_off,Process_data_collect_off,anal_info)
linecut_off,tau_off= Visualize().Readout_inte_optimization_1Q(Raw_data_collect_off,Process_data_collect_off,result_R_inte_opt_off,plot_info_off,None,None,None)
result_R_inte_opt_on= Analysis_engine().Readout_inte_optimization_1Q(Raw_data_collect_on,Process_data_collect_on,anal_info)
linecut_on,tau_on= Visualize().Readout_inte_optimization_1Q(Raw_data_collect_on,Process_data_collect_on,result_R_inte_opt_on,plot_info_on,None,None,None)

PA_alignment_qubit_state_single_shot_plot_same_Fs(Process_data_collect_off[linecut_off],Process_data_collect_on[linecut_on],
                                                  result_R_inte_opt_off[linecut_off],result_R_inte_opt_on[linecut_on],
                                                  tau_off,tau_on,plot_info_off['Target_Fs_value']) 



#%% PA on/off system noise --------------------------------------------------------------------------------------------




# path="/Users/LT/Desktop/QC data/AS5Q4C_remote_at_AS_202409/"
# Load_data_filepath= [path+"PA_off_q4_System_noise_avg_IQtimetrace_Save_data_20240928-1858",
#                       path+"PA_on_q4_System_noise_avg_IQtimetrace_Save_data_20240928-0011",]
# Load_exper_info_filepath= path+"PA_off_q4_System_noise_avg_IQtimetraceExp_parameters_save_20240928-1858"

path="/Users/LT/Desktop/QC data/NCU_202409/"
Load_data_filepath= [path+"PA_off_q0_System_noise_avg_IQtimetrace_Save_data_20240920-1249",
                      path+"PA_on_q0_System_noise_avg_IQtimetrace_Save_data_20240921-0409",]
Load_exper_info_filepath= path+"PA_on_q0_System_noise_avg_IQtimetraceExp_parameters_save_20240921-0409"

load_exper_info(Load_exper_info_filepath,globals())

input_data=[]

for i in range(len(Load_data_filepath)):
    load_data(Load_data_filepath[i],globals())
    input_data.append(result)


def Retrieve_System_noise_avg_IQtimetrace_with_PA(para,Ac_info,analysis_info):
    q=para['q']
    data_input=para['data_input']
    IF=6*1e9-R_F[q]
    BW=1.5*IF
    para_info=dict(A_rf=R_amp[q],frf=R_F[q],kc=analysis_info['kc'],k=analysis_info['k'],BW=BW)
    Avgtimetrace_plot_with_PA(data_input[0][q],data_input[1][q],IF,BW=BW)
    ti=[analysis_info['ti_off'],analysis_info['ti_on']]
    decay_window=[analysis_info['decay_window_off'],analysis_info['decay_window_on']]
    floor_window=[analysis_info['floor_window_off'],analysis_info['floor_window_on']]
    System_noise_analysis_with_PA(data_input[0][q],data_input[1][q],
                                  IF=IF,ti=ti,para_info=para_info, 
                                  Ac_info=Ac_info,n_avg=analysis_info['n_avg'],
                                  decay_window= decay_window,floor_window=floor_window,
                                  signal_gain_detect= analysis_info['signal_gain_detect'],
                                  ini_power=analysis_info['ini_power']
                                  )

para=dict(q='q0',data_input=input_data,)

analysis_info=dict(n_avg=20000,kc=1.724*1e6,k=1.925*1e6,
                    signal_gain_detect=[3000,4500],
                    ti_off=5300*1e-9,ti_on=5300*1e-9,
                    decay_window_off=[5221,7500],decay_window_on=[5221,7500],
                    floor_window_off=[7000,7800],floor_window_on=[7000,7800],
                    ini_power=25) #unit:mV**2

# para=dict(q='q4',data_input=input_data,)

# analysis_info=dict(n_avg=20000,kc=1.174*1e6,k=1.345*1e6,
#                     signal_gain_detect=[3000,4500],
#                     ti_off=5350*1e-9,ti_on=5350*1e-9,
#                     decay_window_off=[5205,7200],decay_window_on=[5205,7200],
#                     floor_window_off=[6500,7800],floor_window_on=[6500,7800],
#                     ini_power=0.17)  #unit: mV**2

Retrieve_System_noise_avg_IQtimetrace_with_PA(para,Ac_info,analysis_info)


