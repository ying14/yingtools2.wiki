<b> <h1> Welcome to the yingtools2 tutorial! 
<h3> This will walk you through some of the functions available in this package

Let's start by loading the package and data from 94 bone marrow transplant patients [published in CID(2012)](https://www.ncbi.nlm.nih.gov/pubmed/22718773). You will also need to have `dplyr`, `ggplot2`, and `phyloseq` installed<br><br>
`library(dplyr)`<br>
`library(ggplot2)`<br>
`library(yingtools2)`<br>
`data(cid94)`<br>
<br>
You'll notice several dataframes: <br><br>
`bsi` contains blood stream infection data <br>
`cdiff` contains clostridium difficile infection data <br>
`hosp` contains information about the patient's hospitalizations <br>
`meds` contains medication data <br>
`pt.cid94` contains patient demographic and transplant data <br>

There's also a phyloseq object called `cid94` that contains microbiota data including stool sample information, otu count data, a taxonomy table, phylogenetic tree, and the reference sequences for each otu

***

Let's dive right in. Suppose we want to look at the microbiota of patients who had positive blood cultures for the pathogen "Klebsiella pneumoniae":<br>

Create a subset of patients that had positive blood cultures with Klebsiella pneumoniae<br>

    kleb <- pt.cid94 %>%
        left_join(bsi) %>%
        filter(organism=="Klebsiella pneumoniae")

Subset our phyloseq object to containing only the patients subsetted above using phyloseq<br>

    sub <- subset_samples(cid94,Patient_ID %in% kleb$Patient_ID)

Melt our phyloseq object into a taxonomy/abundance table<br>

    t <- get.otu.melt(sub)

Plot patient abundances using ggplot2<br>

    t %>%
        arrange(taxon) %>%
        ggplot() +
        geom_bar(aes(x=sample,y=pctseqs,fill=taxon),stat="identity",position="fill") +
        facet_grid(. ~ Patient_ID,scales="free_x")
