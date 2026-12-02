import  pandas as pd 

# --------------------------------------------------------------------------------------------------
# Предобработка dataframe (downcast типов столбцов) 
def preprocessing(df):
    for i in range(len(df.columns)):
        col = df.columns[i]
        
        if str(df[col].dtype) == "float64":
            df[col] = pd.to_numeric(df[col], downcast="float")
        
        elif str(df[col].dtype) == "int64":
            df[col] = pd.to_numeric(df[col], downcast="integer")
            
        elif str(df[col].dtype) == "str":
            if df[col].nunique() <= 20:
                df[col] = df[col].astype("category")
                
    return df   
