#%% AS-remote measurement recovery -------------------------------------------------------------------------------------------------------------------------


from Experiment_setup_AS_DR2 import* #Please import different file for different setup



para_recover,Analysis_data_recover,paths= Recover_exp(file_id="69dface7b15aeedcd76d6ed0",
                                                      Database_file_name='FQV1_202604')

#Save_graph_path= paths['Save_graph_path']
#Database_file_path= paths['Database_file_path']


paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)
Exper_config= Experiment_parameters(para_recover,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data_recover,meas_device)
#%matplotlib qt
%matplotlib inline

#%% NCU measurement recovery -------------------------------------------------------------------------------------------------------------------------


from Experiment_setup_NCU import* #Please import different file for different setup

para_recover,Analysis_data_recover,paths= Recover_exp(file_id="680f06d21f002696b963cad9",
                                                      Database_file_name='NCU_202504_Ke_round2')

Save_graph_path= paths['Save_graph_path']
Database_file_path= paths['Database_file_path']
Exper_config= Experiment_parameters(para_recover,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data_recover,meas_device)
#%matplotlib qt
%matplotlib inline


# %%
