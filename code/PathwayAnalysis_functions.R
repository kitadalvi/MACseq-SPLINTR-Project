library(msigdbr)
library(tidyr)
library(dplyr)
library(RColorBrewer)
library(pheatmap)

### general functions

### get name of a vairable
get_name <- function(var) {
  deparse(substitute(var))
}

### pathway Analysis databases, functions, & colour schemes

### Loading databses from MSigDB

reactome_df <-msigdbr(species = 'Homo sapiens', category = 'C2', subcollection = 'CP:REACTOME')
reactome_df <- reactome_df %>%
  split(x = .$gene_symbol, f = .$gs_name)

go_df <-msigdbr(species = 'Homo sapiens', category = 'C5')
go_df <- go_df %>%
  filter(!grepl("^HP_", gs_name)) %>%
  split(x = .$gene_symbol, f = .$gs_name)


kegg_df <-msigdbr(species = 'Homo sapiens', category = 'C2', subcollection = 'CP:KEGG_MEDICUS')
kegg_df <- kegg_df %>%
  split(x = .$gene_symbol , f = .$gs_name)


hallmark_df <- msigdbr(species = 'Homo sapiens', category = 'H')
hallmark_df <- hallmark_df %>%
  split(x = .$gene_symbol, f = .$gs_name)

pathway_theme_map <- function(pathway_names){

  case_when(
    grepl("IMMUNE|INTERFERON|INFLAMM|CYTOKINE|ANTIGEN|T_CELL|B_CELL|NK|MHC|TLR|INNATE|ADAPTIVE|COMPLEMENT|CYTOKINE|CHEMOKINE|INTERFERON|JAK|STAT|TNF|NFKB|NEUTROPHIL_DEGRANULATION",
          pathway_names, ignore.case = TRUE) ~ "Immune / Inflammation",


    grepl("EGFR|FGFR|VEGF|PDGF|TGF|BMP|WNT|NOTCH|HEDGEHOG|RESPONSE_TO|ANGIOGENESIS",
          pathway_names, ignore.case = TRUE) ~ "Growth factor/ Developmental Signalling",

    grepl("MAPK|AMPK|ERK|PI3K|AKT|MTOR|RAS|RHO|GTPASE|GPCR|G_PROTEIN|SIGNALING_RECEPTOR|SIGNALING_BY|KINASE_ACTIVITY|EIK2AK1|ROBOS|RESPONSE_TO_STIMULI|SIGNALING|CELL_COMMUNICATION",
          pathway_names, ignore.case = TRUE) ~ "Intracellular Signalling",

    ### cell cycle
    grepl("DNA_STRAND_ELONGATION|CELL_CYCLE|CELL_DIVISION|MITOSIS|MITOTIC|MEIOTIC|MEIOSIS|G1|S_PHASE|G2|CHECKPOINT|APC_C|CDK|CYCLIN|REPLICATION|CHROMOSOME_SEGREGATION|CHROMOSOME_CONDENSATION|CHROMOSOME_SEPARATION|REPLICATIVE",
          pathway_names, ignore.case = TRUE) ~ "Cell Cycle / Division",

    ### cell stress/ death
    grepl("APOPTOSIS|APOPTOTIC|PYROPTOSIS|NECROPTOSIS|FERROPTOSIS|AUTOPHAGY|DNA_DAMAGE|STRESS|UNFOLDED_PROTEIN|PROGRAMMED_CELL|CELL_DEATH",
          pathway_names, ignore.case = TRUE) ~ "Cell Death / Stress Response",

    ### metabolism
    grepl("CHOLESTEROL|STEROL|LIPID|FATTY_ACID|FATTY_ACID|TRIGLYCERIDE|PHOSPHOLIPID|SPHINGOLIPID|LIPOPROTEIN|BILE_ACID|BILE_ACID|METABOLISM_OF_LIPIDS|SREBP|SREBF",
          pathway_names, ignore.case = TRUE) ~ "Lipid and Cholesterol Metabolism",
    grepl("GLYCAN|GLYCOSYLATION|GLYCOPROTEIN|PROTEOGLYCAN|N_LINKED|O_LINKED",
          pathway_names, ignore.case = TRUE) ~ "Glycan Metabolism/ Glycosylation",
    grepl("GLYCOLYSIS|GLUCONEOGENESIS|GLUCOSE|GLYCOGEN|GALACTOSE|FRUCTOSE|MANNOSE|CARBOHYDRATE|PENTOSE|HEXOSE",
          pathway_names, ignore.case = TRUE) ~ "Carbohydrate Metabolism",
    grepl("NUCLEOTIDE|PURINE|PYRIMIDINE|NUCLEOSIDE|ADENINE|GUANINE|CYTOSINE|THYMINE|URACIL",
          pathway_names, ignore.case = TRUE) ~ "Nucleotide Metabolism",
    grepl("AMINO_ACID|TRYPTOPHAN|TYROSINE|PHENYLALANINE|GLUTAMATE|GLUTAMINE|ARGININE|PROLINE|METHIONINE|SERINE|GLYCINE|CYSTEINE|LEUCINE|ISOLEUCINE|VALINE",
          pathway_names, ignore.case = TRUE) ~ "Amino Acid Metabolism",
    grepl("TCA|CITRIC_ACID|OXYGEN_LYASE|OXIDATIVE_PHOSPHORYLATION|OXPHOS|RESPIRATORY_ELECTRON_TRANSPORT|ELECTRON_TRANSPORT_CHAIN|ATP_SYNTHESIS|MITOCHONDRIAL_RESPIRATION|KREBS|OXIDOREDUCTASE|RESPIRATORY_CHAIN",
          pathway_names, ignore.case = TRUE) ~ "Energy Metabolism",
    grepl("METABOL|CATABOL|CATALYTIC",
          pathway_names, ignore.case = TRUE) ~ "General Metabolism",
    grepl("RNA_METABOLISM|TRNA_METABOLISM|MRNA_METABOLISM",
          pathway_names, ignore.case = TRUE) ~ "RNA Metabolism",

    ### RNA processing
    grepl("TRANSLATION|RIBOSOME|SPLICING|RNA|TRANSCRIPTION|RNA_POLYMERASE|MRNA|RRNA|TRNA|PROCESSING|SPLICEOSOMAL|RIBONUCLE|SNRNP",
          pathway_names, ignore.case = TRUE) ~ "Gene Expression / RNA Processing",

    ### Epigenetics
    grepl("DNA_REPAIR|REPLICATION|TELOMERE|CHROMATIN|NUCLEOSOME|EPIGEN|HISTONE|METHYLATION",
          pathway_names, ignore.case = TRUE) ~ "Genome Maintenance / Epigenetics",

    ### Devlopment/differentiation
    grepl("DEVELOP|DIFFERENTIATION|MORPHOGEN|EMBRYO|AXIS|NEUROGEN|CELL FATE",
          pathway_names, ignore.case = TRUE) ~ "Development / Differentiation",

    ### Adhesion
    grepl("ECM|EXTRACELLULAR|INTEGRIN|ADHESION|COLLAGEN|MIGRATION|CYTOSKELETON|ACTIN|MICROTUBULE|MOTILITY|CELL_JUNCTION|ANCHORING_JUNCTION|CELL_SURFACE",
          pathway_names, ignore.case = TRUE) ~ "ECM / Adhesion / Cytoskeleton",

    ### Transport
    grepl("VESICLE|ENDOCYTOSIS|EXOCYTOSIS|GOLGI|ER|LYSOSOME|PEROXISOME|TRANSPORT|IMPORT_INTO|NUCLEOLUS|AUTOPHAGOSOME|MITOHAGY",
          pathway_names, ignore.case = TRUE) ~ "Transport / Organelle Function",

    ### Cancer
    grepl("CANCER|CARCINOMA|MELANOMA|LEUKEMIA|TUMOR|ONCOGEN|P53|ONCOGENIC",
          pathway_names, ignore.case = TRUE) ~ "Cancer / Disease",

    ### Protein interaction
    grepl("PROTEIN_BINDING|PROTEIN_INTERACTION|PROTEIN_COMPLEX|DIMERIZATION|MULTIMERIZATION|PROTEIN_CONTAINING_COMPLEX|PROTEIN_IMPORT",
          pathway_names, ignore.case = TRUE) ~ "Protein Interaction/Binding",

    ### Perotein degradation
    grepl("UBIQUITIN|UBIQUITINATION|PROTEASOME|PROTEASOMAL|DEGRADATION|E3_LIGASE|E2_CONJUGATING|PROTEIN_TURNOVER|PEPTIDASE",
          pathway_names, ignore.case = TRUE) ~ "Protein Degradation",

    ### Cellular organisation
    grepl("ORGANIZATION|ORGANISATION",
          pathway_names, ignore.case = TRUE) ~ "Cellular Organisation",

    ## Biosynthetic Process
    grepl("BIOSYNTHETIC_PROCESS",
          pathway_names, ignore.case = TRUE) ~ "Biosynthetic Process",

    ## ION_BINDING
    grepl("ION_BINDING",
          pathway_names, ignore.case = TRUE) ~ "Ion Binding",

    TRUE ~ "Other / Unclassified"
  )
}

theme_colours <- c(
  "Immune / Inflammation" = "#b5e48c",
  "Cancer / Disease" = "#76c893",
  "Cell Death / Stress Response" = "#76c893",

  "Cell Cycle / Division" = "#09AF9D",

  "Intracellular Signalling" = "#023e8a",
  "Growth factor/ Developmental Signalling" = "#00b4d8",

  "Carbohydrate Metabolism" = "#7b1e7a",
  "Lipid and Cholesterol Metabolism" = "#6a00f4",
  "Amino Acid Metabolism" = "#8900f2",
  "Nucleotide Metabolism" = "#a100f2",
  "Energy Metabolism" = "#b100e8",
  "Glycan Metabolism/ Glycosylation" = "#bc00dd",
  "General Metabolism" = "#d100d1",
  "RNA Metabolism" = "#7300ff",


  "Gene Expression / RNA Processing" = "#ec7d10",
  "Genome Maintenance / Epigenetics" = "#ffbc0a",


  "ECM / Adhesion / Cytoskeleton" = "#C90076",
  "Transport / Organelle Function" = "#fa57c1",
  "Cellular Organisation" = "#fa57c1",

  "Development / Differentiation" = "#9ac4f8",

  "Protein Interaction/Binding" = "#73d2de",
  "Protein Degradation" = "#9df7e5",

  "Biosynthetic Process" = "#e10531",
  "Ion Binding" = "#ae001a",

  "Other / Unclassified" = "grey"
)

### theme counts for 1 fgsea result
get_theme_counts <- function(df){

  df %>%
    filter(!is.na(theme)) %>%
    count(theme, name = "n_pathways")
}

### theme counts for multiple fgsea results
make_theme_table <- function(...){

  dfs <- list(...)

  counts <- lapply(dfs, function(df){
    df %>%
      dplyr::filter(!is.na(theme)) %>%
      dplyr::count(theme)
  })

  names(counts) <- paste0("res", seq_along(counts))

  for(i in seq_along(counts)){
    names(counts[[i]])[2] <- names(counts)[i]
  }

  out <- Reduce(function(x, y) full_join(x, y, by = "theme"), counts)

  out[is.na(out)] <- 0

  out %>%
    mutate(total = rowSums(across(-theme))) %>%
    arrange(desc(total))
}

### get NES from GSEA results
get_NES <- function(res, pathways) {
  out <- setNames(rep(0, length(pathways)), pathways)
  match_idx <- match(res$pathway, pathways)
  out[match_idx[!is.na(match_idx)]] <- res$NES[!is.na(match_idx)]
  return(out)
}

col_palette <- colorRampPalette(brewer.pal(11, "RdBu"))(100)


