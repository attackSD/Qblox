#%%
from pymongo import MongoClient
import gridfs 
from bson import ObjectId
from datetime import datetime
import pickle
from bson.binary import Binary
import numpy as np

#========== Connection ===========  #"mongodb://localhost:27017/"
uri = "mongodb://QC-Team:6537565375@140.115.31.32:27017/Qubit-Measurement?authSource=admin" # Setting the uri to connect MongoDB
NAS_CLINT = MongoClient(uri) # Connect to MongoDB
myDB = NAS_CLINT["Qubit-Measurement"] #Experimental-data


    

def Save_format(paths,q,Exp_name,Exp_time,hareware_cfg,Exp_para,Anal_para,Raw_data):
    dict_s={}
    dict_s.update(dict(Exp_name=q+'_'+Exp_name))
    dict_s.update(paths)  
    dict_s.update(Exp_time)
    dict_s.update(hareware_cfg)
    dict_s.update(dict(Exp_para=Exp_para.para)) 
    dict_s.update(dict(Anal_para=pickle.dumps(Anal_para.para)))    
    dict_s.update(dict(data=pickle.dumps(Raw_data)))
    return dict_s

def Save_to_Mongo(dict_in):
    myCol = myDB[dict_in['Database_file_path']] # Create an object that holds existing collection
    result= myCol.insert_one(dict_in) # Insert a dictionary into collection
    return str(result.inserted_id)


def Write_txt(filename,q,experiment_name,id,start,end):
    path = filename+q+'_'+experiment_name+'_'+id+'.txt'
    f = open(path, 'w')
    f.write(str(start)+'\n')
    f.write(str(end))
    f.close()    


def Save_to_Mongo_in_chunk(dict_in):
    #* creating bucket
    custom_bucket = gridfs.GridFSBucket(myDB, bucket_name=dict_in['Database_file_path'])
    #* setting the files that in .files collection
    Meta_data_dict= {'Exp_start_time':dict_in['Exp_start_time'],'Exp_end_time':dict_in['Exp_end_time']}
    Meta_data_dict.update(dict_in['Exp_para'])
    with custom_bucket.open_upload_stream(
        dict_in['Exp_name'], chunk_size_bytes=16000000, 
        metadata=Meta_data_dict
    ) as grid_in:
        grid_in.write(pickle.dumps(dict_in))
    return str(grid_in._id)


def Recover_exp(file_id,Database_file_name):
    try:
        custom_bucket = gridfs.GridFSBucket(myDB, bucket_name=Database_file_name)
        file_id_input = ObjectId(file_id)
        condition = {"_id":file_id_input}
        with custom_bucket.open_download_stream(condition['_id']) as download_stream:
            file_data = download_stream.read()
        data = pickle.loads(file_data)
        para_recover= data['Exp_para']
        if type(data['Anal_para'])== bytes:
            Analysis_data_recover= pickle.loads(data['Anal_para'])
        else:
             Analysis_data_recover= data['Anal_para']
        Save_graph_path= data['Save_graph_path']
        Database_file_path= data['Database_file_path']
        paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)
        return para_recover,Analysis_data_recover,paths
    except:
        myCol = myDB[Database_file_name]
        file_id_input = ObjectId(file_id)
        condition = {"_id":file_id_input}
        data = myCol.find_one(condition)
        para_recover= data['Exp_para']
        if type(data['Anal_para'])== bytes:
            Analysis_data_recover= pickle.loads(data['Anal_para'])
        else:
             Analysis_data_recover= data['Anal_para']
        Save_graph_path= data['Save_graph_path']
        Database_file_path= data['Database_file_path']
        paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)
        return para_recover,Analysis_data_recover,paths
    
    
def Retrieve_exp(file_id, Database_file_name):
    file_id_input = ObjectId(file_id)
    
    try:
        custom_bucket = gridfs.GridFSBucket(myDB, bucket_name=Database_file_name)
        with custom_bucket.open_download_stream(file_id_input) as download_stream:
            file_data = download_stream.read()
        data = pickle.loads(file_data)
        
        para_recover = data['Exp_para']
        if type(data['Anal_para']) == bytes:
            Analysis_data_recover = pickle.loads(data['Anal_para'])
        else:
            Analysis_data_recover = data['Anal_para']
        Raw_data = pickle.loads(data['data'])
        return para_recover, Analysis_data_recover, Raw_data

    except gridfs.errors.NoFile:
        myCol = myDB[Database_file_name]
        data = myCol.find_one({"_id": file_id_input})
        
        if data is None:
            raise ValueError("ID not found")

        if data.get('data_structure') == 'split_chunks':
                
                    
                    Data_Col = myDB[Database_file_name + "_Data"]
                    cursor = Data_Col.find({"experiment_id": file_id_input}).sort("round_index", 1)
                    
                    collected_data = []
                    
                    for doc in cursor:
                        blob = doc['data_blob']
                        round_data = pickle.loads(blob)
                        collected_data.append(round_data)
                    
                    try:
                        Raw_data = list(map(list, zip(*collected_data)))
                    except:

                        Raw_data = collected_data
        else:
            Raw_data = pickle.loads(data['data'])

        para_recover = data['Exp_para']
        if type(data.get('Anal_para')) == bytes:
            Analysis_data_recover = pickle.loads(data['Anal_para'])
        else:
            Analysis_data_recover = data.get('Anal_para')

        return para_recover, Analysis_data_recover, Raw_data 
    
    
def Init_Split_Exp(dict_in):

    Header_Col = myDB[dict_in['Database_file_path']] 

    header_dict = {
        'Exp_name': dict_in['Exp_name'],
        'Exp_start_time': dict_in.get('Exp_start_time', datetime.now()),
        'Exp_end_time': None,
        'Exp_para': dict_in['Exp_para'],
        'Anal_para': dict_in['Anal_para'],
        'Save_graph_path': dict_in.get('Save_graph_path', ''),
        'Database_file_path': dict_in['Database_file_path'], 
        'status': 'running',
        'data_structure': 'split_chunks' 
    }
    
    for key, val in dict_in.items():
        if key not in header_dict and key != 'data':
            header_dict[key] = val

    result = Header_Col.insert_one(header_dict)
    return str(result.inserted_id)


def Save_Round_to_Mongo(dict_in, id, round, data):

    Data_Col = myDB[dict_in['Database_file_path'] + "_Data"]
    data_bytes = pickle.dumps(data)
        
    doc = {
            'experiment_id': ObjectId(id),   
            'round_index': round,            
            'data_blob': Binary(data_bytes), 
            'timestamp': datetime.now()
        }
    Data_Col.insert_one(doc)


def Finish_Split_Exp(dict_in, id, Exp_end_time=None):

    if Exp_end_time is None:
        Exp_end_time = datetime.now()
        
    Header_Col = myDB[dict_in['Database_file_path']]
    Header_Col.update_one(
        {'_id': ObjectId(id)},
        {'$set': {'Exp_end_time': Exp_end_time, 'status': 'finished'}}
    )
    return str(id)

# %%
