# Example input files

## sample_metadata.csv

```csv
sample_id,file_name,group,batch,injection_order,is_qc,subject_id,time
S001,S001.mzML,Control,Batch1,1,false,P001,0
S002,S002.mzML,Control,Batch1,2,false,P002,0
S003,S003.mzML,Case,Batch1,3,false,P003,0
QC01,QC01.mzML,QC,Batch1,4,true,QC,0
```

## feature_table.csv

```csv
feature_id,mz,rt,S001,S002,S003,QC01
M100T250,100.1234,250.5,120000,118000,250000,130000
M150T300,150.0789,300.1,50000,51000,30000,52000
```

## metabolite_library.csv

```csv
metabolite_id,metabolite_name,exact_mass,rt,formula,pathway,kegg_id,hmdb_id
C00031,Glucose,180.0634,320.0,C6H12O6,Glycolysis,C00031,HMDB0000122
C00022,Pyruvate,88.0160,180.0,C3H4O3,Glycolysis,C00022,HMDB0000243
```

## pathway_database.csv

```csv
pathway,metabolite_id,metabolite_name
Glycolysis,C00031,Glucose
Glycolysis,C00022,Pyruvate
TCA cycle,C00036,Oxaloacetate
```
