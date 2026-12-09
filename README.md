# BIOM-5350-Final-Project-Munson
R script containing the code to analyze three C. elegant scRNA-seq data to compare expression of Mediator genes across neuronal subclasses. L1 and adult_aggregate gene x cell-type tables were acquired from a pins board in the cengen-reference-data repository of the cengenproject GitHub. L4 neuron only Seurat object was downloaded from the CeNGEN website.

The following script is organized in sequential steps that load the data, perform quality control and normalization of the L4_hermaphrodite Seurat object, process, filter, and organize the data for the genes and cell types of interest, calculate the metric of interest, and finally output the results in a series of three graphs. The script can be run in one chunk in R Studio or in a Cocalc notebook with the kernel set to R.

The figure of merit (three graphs, one for each data set) will be output in Step 11 and, in Cocalc, should appear beneath the cell in which the code was run.

The scripts begins on line 10 with "Step 1" 

#Step 1: Load the necessary R packages
library(tidyverse)
library(dplyr)
library(Seurat)

#Step 2: Load in the three data files from the P00_Final_Project_Data folder
L1_hermaphrodite_initial <- readRDS("/home/user/P00_Final_Project_Data/L1_herm.rds")
L4_hermaphrodite_initial <- readRDS("/home/user/P00_Final_Project_Data/100720_L4_neuron_only_Seurat_with_RIV_SMD_stressed.rds")
adult_hermaphrodite_initial <- readRDS("/home/user/P00_Final_Project_Data/adult_herm.rds") 

#Step 3: Create the character vectors and data frames that will be used later to filter and label the different scRNA-seq data sets
mediator_gene_list <- c("cdk-8", "dpy-22", "let-19", "cic-1", "mdt-6", "mdt-8", "mdt-11", "mdt-17", "mdt-18", "mdt-19", "mdt-20", "mdt-22", "mdt-30", "sop-3", "mdt-4", "let-49", "mdt-9", "mdt-10", "mdt-21", "mdt-26", "mdt-31", "rgr-1", "mdt-15", "sur-2", "lin-25", "mdt-27", "mdt-29") #a list of the names of the genes that encode the Mediator complex components
mediator_WB_gene_id_list <- c("WBGene00000409", "WBGene00001081", "WBGene00002295", "WBGene00000506", "WBGene00003164", "WBGene00007013", "WBGene00007015", "WBGene00007017", "WBGene00007018", "WBGene00007019", "WBGene00007020", "WBGene00010183", "WBGene00004125", "WBGene00004946", "WBGene00003986", "WBGene00002324", "WBGene00014938", "WBGene00007014", "WBGene00007704", "WBGene00016115", "WBGene00007026", "WBGene00004343", "WBGene00007016", "WBGene00006349", "WBGene00003011", "WBGene00007023", "WBGene00007025") #a list of the WormBase gene IDs of the genes that encode the Mediator complex components
neuron_list <- c("AVF", "AVH", "RIA", "AUA", "I5", "AIZ", "VB02", "VD-DD", "RMD-LR", "AVK", "ASJ", "ASG", "AIM", "VC", "RIC", "ADE", "AIN", "RME-DV", "AIB", "SIA", "ADA", "RIV", "AIA", "RIM", "CEP", "AVJ", "AVM", "ASK", "ASER", "ALM", "AS", "AFD", "PQR", "BDU", "RIG", "RIB", "ASI", "RIR", "SAB", "PHB", "VB01", "HSN", "VC-4-5", "AWC-ON", "AVA", "LUA", "DA", "IL2-DV", "PVP", "MI", "VA", "ALA", "ADL", "AVE", "PLN", "SMD", "DVB", "RIF", "URA", "RMF", "ASEL", "SIB", "IL2-LR", "SDQ", "RMG", "AVL", "VB",  "SAA", "PVW", "ALN", "AVG", "PVQ", "FLP", "AWA", "AVB", "ASH", "AWC-OFF", "DB", "AQR", "IL1", "PDE", "PDA", "RME-LR", "RIS", "MC", "M5", "M2", "PHC", "RIH", "PHA", "PLM", "SMB", "RMD-DV", "RIP", "RMH", "RID", "DVC", "PVD", "PVM", "I4", "PVC", "URY", "URX", "AIY", "BAG", "URB", "AVD", "I6", "PVN", "AWB", "M4", "DB01", "I1", "M3", "PVT", "ADF", "OLQ", "PDB", "DVA", "RIV-stressed", "PVR", "DA9", "VA12", "M1", "OLL", "CAN", "SMD-stressed", "I2", "NSM", "I3") #a list of the 130 neuronal cell types present in the L4_hermaphrodite data
neuron_classifier <- data.frame(Neuron_class = c("Interneuron", "Interneuron (ventral cord)", "Interneuron (ring)", "Interneuron", "Interneuron (pharyngeal)", "Interneuron (amphid)", "Motor", "Motor", "Interneuron and Motor", "Interneuron", "Sensory", "Chemosensory", "Interneuron (amphid)", "Motor", "Interneuron (ring)", "Mechanosensory", "Interneuron (amphid)", "Motor", "Interneuron (amphid)", "Interneuron", "Interneuron (ring)", "Interneuron (ring)", "Interneuron (amphid)", "Motor", "Mechanosensory", "Interneuron (ventral cord)", "Mechanosensory", "Sensory", "Chemosensory", "Mechanosensory", "Motor", "Sensory", "Sensory", "Interneuron", "Interneuron (ring)", "Interneuron (ring)", "Chemosensory", "Interneuron (ring)", "Interneuron (ring)", "Chemosensory", "Motor", "Motor", "Motor", "Chemosensory", "Interneuron (ventral cord)", "Interneuron", "Motor", "Sensory", "Interneuron", "Interneuron and Motor", "Motor", "Interneuron and Sensory", "Chemosensory", "Interneuron (ventral cord)", "Interneuron", "Interneuron and Motor", "Interneuron and Motor", "Interneuron (ring)", "Motor", "Interneuron and Motor", "Chemosensory", "Motor", "Sensory", "Interneuron", "Interneuron (ring)", "Interneuron (ring and ventral cord)", "Motor", "Interneuron (ring)", "Interneuron", "Sensory", "Interneuron (ventral cord)", "Interneuron", "Sensory", "Chemosensory", "Interneuron (ventral cord)", "Sensory", "Chemosensory", "Motor", "Sensory", "Mechanosensory", "Mechanosensory", "Motor", "Motor", "Interneuron (ring)", "Motor", "Motor", "Motor", "Sensory", "Interneuron (ring)", "Chemosensory", "Mechanosensory", "Interneuron and Motor", "Interneuron and Motor", "Interneuron (ring)", "Interneuron and Motor", "Interneuron (ring)", "Interneuron (ring)", "Sensory", "Mechanosensory", "Interneuron (pharyngeal)", "Interneuron (ventral cord)", "Sensory", "Interneuron (ring)", "Interneuron (ring)", "Chemosensory", "Interneuron", "Interneuron (ventral cord)", "Interneuron (ventral cord)", "Interneuron and Motor", "Sensory", "Motor", "Motor", "Interneuron (ventral cord)", "Motor", "Interneuron", "Chemosensory", "Mechanosensory", "Motor", "Interneuron (ring)", "Interneuron (ring)", "Interneuron", "Motor", "Motor", "Motor", "Mechanosensory", "Interneuron", "Motor", "Interneuron (pharyngeal)", "Motor", "Interneuron (pharyngeal)"), cell_type = c("AVF", "AVH", "RIA", "AUA", "I5", "AIZ", "VB02", "VD-DD", "RMD-LR", "AVK", "ASJ", "ASG", "AIM", "VC", "RIC", "ADE", "AIN", "RME-DV", "AIB", "SIA", "ADA", "RIV", "AIA", "RIM", "CEP", "AVJ", "AVM", "ASK", "ASER", "ALM", "AS", "AFD", "PQR", "BDU", "RIG", "RIB", "ASI", "RIR", "SAB", "PHB", "VB01", "HSN", "VC-4-5", "AWC-ON", "AVA", "LUA", "DA", "IL2-DV", "PVP", "MI", "VA", "ALA", "ADL", "AVE", "PLN", "SMD", "DVB", "RIF", "URA", "RMF", "ASEL", "SIB", "IL2-LR", "SDQ", "RMG", "AVL", "VB",  "SAA", "PVW", "ALN", "AVG", "PVQ", "FLP", "AWA", "AVB", "ASH", "AWC-OFF", "DB", "AQR", "IL1", "PDE", "PDA", "RME-LR", "RIS", "MC", "M5", "M2", "PHC", "RIH", "PHA", "PLM", "SMB", "RMD-DV", "RIP", "RMH", "RID", "DVC", "PVD", "PVM", "I4", "PVC", "URY", "URX", "AIY", "BAG", "URB", "AVD", "I6", "PVN", "AWB", "M4", "DB01", "I1", "M3", "PVT", "ADF", "OLQ", "PDB", "DVA", "RIV-stressed", "PVR", "DA9", "VA12", "M1", "OLL", "CAN", "SMD-stressed", "I2", "NSM", "I3")) #a dataframe of the 130 neuronal cell types and their corresponding subclass

#Step 4: Filter the adult_hermaphrodite and L1_hermaphrodite gene x cell-type tables to contain only the genes and cell types of interest
L1_hermaphrodite_gene_filtered <- L1_hermaphrodite_initial %>% filter(gene %in% mediator_gene_list) #mediator_gene_list selects only the genes encoding the Mediator complex components
L1_hermaphrodite_filtered <- L1_hermaphrodite_gene_filtered %>% filter(cell_type %in% neuron_list) #neuron_list selects only the 130 cell types present in the L4_hermpahrodite data
adult_hermaphrodite_gene_filtered <- adult_hermaphrodite_initial %>% filter(gene %in% mediator_gene_list) #mediator_gene_list selects only the genes encoding the Mediator complex components
adult_hermaphrodite_filtered <- adult_hermaphrodite_gene_filtered %>% filter(cell_type %in% neuron_list) #neuron_list selects only the 130 cell types present in the L4_hermpahrodite data

#Step 5: Process the L4_hermpahrodite Seurat object so that it can undergo quality control and analysis
#the dataset was produced using an old version of the Seurat package and is thus not completely compatible with the current package/commands. Creating a new Seurat object using the counts and metadata from the original will allow for quality control, normalization, and data analysis to be performed without technical difficulties
L4_hermaphrodite_updated <- UpdateSlots(L4_hermaphrodite_initial)
L4_counts <- GetAssayData(L4_hermaphrodite_updated, assay = "RNA", layer = "counts")
L4_hermaphrodite_new <- CreateSeuratObject(counts = L4_counts, assay = "RNA", meta.data = L4_hermaphrodite_initial@meta.data, project = "L4_hermaphrodite")

#Step 6: Quality Control and normalization of the new L4_hermaphrodite Seurat object
L4_hermaphrodite_subset <- subset(L4_hermaphrodite_new, subset = nFeature_RNA > 100 & nFeature_RNA < 2500)
L4_hermaphrodite_normalized <- NormalizeData(L4_hermaphrodite_subset)

#Step 7: Calculate the average gene expression per cell type for the processed L4_hermaphrodite Seurat object and convert the output to a dataframe for further analysis
L4_hermaphrodite_avg_expression <- AverageExpression(L4_hermaphrodite_normalized, feature = mediator_WB_gene_id_list, group.by = "Cell.type", layer = "data")$RNA #setting feature equal to the list of WormBase Mediator gene IDs created earlier allows for calculation of average expression for only the genes of interest
L4_hermaphrodite_avg_expression_df <- as.data.frame(L4_hermaphrodite_avg_expression)

#Step 8: Format the new dataframe to be better suited for future analysis.
L4_hermaphrodite_df <- rownames_to_column(L4_hermaphrodite_avg_expression_df, var = "gene_id") #Convert the row names to a column of WormBase gene IDs
L4_hermaphrodite_df_long <- pivot_longer(L4_hermaphrodite_df, cols = all_of(neuron_list), names_to = "cell_type", values_to = "avg_expr") #Pivot the dataframe to be long with one column for cell type, one column for average expression, and one column for gene ID (matches the format of the adult and L1 tables)
#Add a column with gene names to the dataframe of L4_hermaphrodite average Mediator gene expression 
L4_hermaphrodite_labelled<- L4_hermaphrodite_df_long %>% left_join(adult_hermaphrodite_filtered %>% select(gene_id, gene), by="gene_id", multiple = "first")  #can import the gene name column from the adult_hermaphrodite table since it contains both gene name and WormBase gene ID #multiple = “first” ensures extra/duplicate rows are not added to the L4_hermaphrodite dataframe since the WormBase gene IDs are present multiple times in the adult_hermpahrodite table (once for every cell type)

#Step 9: Add a column containing the subclass to which each neuron cell type belongs to each table
L4_hermaphrodite_final <- L4_hermaphrodite_labelled %>% left_join(neuron_classifier %>% select(cell_type, Neuron_class), by="cell_type", multiple = "first")
adult_hermaphrodite_final <- adult_hermaphrodite_filtered %>% left_join(neuron_classifier %>% select(cell_type, Neuron_class), by="cell_type", multiple = "first")
L1_hermaphrodite_final <- L1_hermaphrodite_filtered %>% left_join(neuron_classifier %>% select(cell_type, Neuron_class), by="cell_type", multiple = "first")

#Step 10: Analyze the data. For each combination of neuronal subclass x Mediator gene, calculate the mean of the average expression of the given gene for the cell types that make up the subclass. Then, create a new variable with only the five genes with the greatest calculated mean for each neuronal subclass.
summary_L1 <- L1_hermaphrodite_final%>% group_by(Neuron_class, gene) %>% summarise(mean_expr_class = mean(avg_expr)) %>% arrange(desc(mean_expr_class)) %>% slice_head(n=5)
summary_L4 <- L4_hermaphrodite_final%>% group_by(Neuron_class, gene) %>% summarise(mean_expr_class = mean(avg_expr)) %>% arrange(desc(mean_expr_class)) %>% slice_head(n=5)
summary_adult <- adult_hermaphrodite_final%>% group_by(Neuron_class, gene) %>% summarise(mean_expr_class = mean(avg_expr)) %>% arrange(desc(mean_expr_class)) %>% slice_head(n=5)

#Step 11: For each neuronal subclass, plot the five genes with the greatest calculated mean of average expression.
summary_L1 %>% ggplot(aes(x=gene, y=mean_expr_class, fill=gene)) + geom_col() + facet_wrap(~Neuron_class, scales="free") + labs(title = "Top 5 Most Highly Expressed Mediator Genes in L1 Hermaphrodites per Neuron Subclass", x = NULL, y = "mean expression") + theme(axis.text.x = element_text(angle=45, hjust=1)) #scales = “free” allows the x-axis for each neuronal subclass graph to contain only the five genes plotted for that subclass rather than all genes plotted at least once across all subclasses.
summary_L4 %>% ggplot(aes(x=gene, y=mean_expr_class, fill=gene)) + geom_col() + facet_wrap(~Neuron_class, scales="free") + labs(title = "Top 5 Most Highly Expressed Mediator Genes in L4 Hermaphrodites per Neuron Subclass", x = NULL, y = "mean expression") + theme(axis.text.x = element_text(angle=45, hjust=1))
summary_adult %>% ggplot(aes(x=gene, y=mean_expr_class, fill=gene)) + geom_col() + facet_wrap(~Neuron_class, scales="free") + labs(title = "Top 5 Most Highly Expressed Mediator Genes in Adult Hermaphrodites per Neuron Subclass", x = NULL, y = "mean expression") + theme(axis.text.x = element_text(angle=45, hjust=1))

#Step 12: Print out Session Info
sessionInfo()
