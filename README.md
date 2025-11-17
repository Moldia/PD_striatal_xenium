# Background
- There are 48 samples on 16 slides (16 * 3)
    - 24 PD (8 F, 16 M)  
    - 24 Control (12 F, 12 M)  
    - Two cohorts (6 NIH, 42 Harvad)  
    - Age (58 - >90); two samples 25 years-old  
- Human brain panel + 100 custom genes (~300 genes)
- Consists of three sub-projects:

## Data 
latest data consisting of modules as well as niches/domains (identified by NicheCompass) is stored in `adata_annotated_modules_domains_sparse.h5ad`. The file is located in:
`projects/PD_striatal_xenium/data/adata_annotated_modules_domains_sparse.h5ad` or in `PD_XENIMUM` in GDrive.  


## Projects 

**Project 1: Defining interneuron population, as reference map, using three healthy samples**   
-  ~1.6 million cells. 
- 3 (samples) x 2 (regions) = 6 in total   
- Cell frequencies are different. 
- There is a draft on [biorxiv]()

**Project 2: Disease map**
- Identifying cell populations and comparing them with health reference map. 
- Spatial analysis. 
- Differential expression analysis between regions (healthy vs disease). 
- Data sharing (Local server/Storage_three). 
-  Important factors to take into account:    
            - Density of RNA is a bit scattered.   
            - There are floating RNA; coming from cell projecting.     
            - Time of the diagnosis and sample collection.   
            - Cell segmentation with Xenium workflow seems to be fine. In addition segmentation free approach(es) can be tested.   
            - Postmortem index.   
            - Meta-data is required to annotate the samples or use as co-factor(s) in the data analysis. 

**Project 3: Changes in oligos**
- Based on project 2
- Juanma from the group is working on this

Following photos show the setup and project scheme. 

![Project summary](https://github.com/Moldia/PD_striatal_xenium/blob/main/Doc/Parkinson_Project_Scheme.jpg)  

![Parkinson_slides_setup](https://github.com/Moldia/PD_striatal_xenium/blob/main/Doc/Parkinson_slides_setup.jpg)


# Meeting March 4th  

During the meeting led by @sergiomarco25, two tracks were discussed:
- Project specific workflow
- Building pipeliens and ecosystem

## Building pipelines and ecosystem 
- This can be synchronized with project specific analysis.  
- One of the priority here is to use [SpatialData](https://pypi.org/project/spatialdata/).   
- In terms of common analysis environment, [spatial2022](https://github.com/NBISweden/workshop-spatial/blob/main/labs/environment_spatial2022.yml) conda environment built for [Spatial Omics course](https://uppsala.instructure.com/courses/58516/pages/schedule), can be used.   
- One suggestion here is to convert this repo to a template to be used for future projects with the same data type.  

## Project specific workflow  
This project can be divided in three major parts:
- Converting the anndata to SpatialData
- Preprocessing:
  - Identifying cell populations; Here this can be divided into: i) overall analysis ii) oligo analysis
- Detailed downstream analysis consisting of:
  - Spatial statistics
  - Domain finder
  - Cell-cell communication
  - Sample composition
 
![Project plan](https://github.com/Moldia/PD_striatal_xenium/blob/main/Doc/Project_plan_schematic.jpg)


## Update 200624
- Maria- has done cell type clustering and annotation -> to be done (interneuron subclassification)
- Domain annotation -> Maria is done with Banksy on individual samples, Nima is checking p2r (& Christophe)
- Metadata is very variable. A lot of diseases (Cardiovascular disease, alzheimer disease...)
PLAN
- Maria transfer data to Nima. 
- Finalize annotation (Sergio)
- Maria finnishes Banksy domain identification -> Annotation
- Nima tries points2region
- AFTER: We will generate pairwise Nhood enrichment


## Update 202510
- Pairwise comparisons and association with metadata (read more [here](https://github.com/Moldia/PD_striatal_xenium/issues/17)).
- All the pairwise comparisons are stored in this notebook.
- 
