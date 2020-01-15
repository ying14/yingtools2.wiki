## Dependencies
In order to use the `lefse` wrapper function in yingtools2 you'll need to have lefse installed in your $PATH. Installation instructions can be found [here](https://bitbucket.org/biobakery/biobakery/wiki/lefse#rst-header-id5)

If you do not have root access to add LEfSe to your $PATH, you can download the [zip](https://bitbucket.org/nsegata/lefse/get/default.zip) and then set your R working directory to that unzipped folder (nsegeta....), with a slight modification you can use the `lefse` wrapper. Modified function is below:

     lefse2 <- function (phy, class, subclass = NA, subject = NA, anova.alpha = 0.05, 
                    wilcoxon.alpha = 0.05, lda.cutoff = 2, wilcoxon.within.subclass = FALSE, 
                    one.against.one = FALSE, mult.test.correction = 0, make.lefse.plots = FALSE, 
                    by_otus = FALSE, levels = rank_names(phy)) { 
            keepvars <- c(class, subclass, subject, "sample")
            keepvars <- unique(keepvars[!is.na(keepvars)])
            samp <- get.samp(phy)[, keepvars]
            if (by_otus) {
              otu <- get.otu.melt(phy, sample_data = FALSE)
              otu.levels <- otu %>% 
                mutate(taxon = otu) %>% 
                group_by(sample,taxon) %>% 
                dplyr::summarize(pctseqs = sum(pctseqs)) %>% 
                mutate(taxon = gsub(" ", "_", taxon))
            }else{
              otu <- get.otu.melt(phy, sample_data = FALSE)
              otu.list <- lapply(1:length(levels), function(i) {
                lvls <- levels[1:i]
                lvl <- levels[i]
                otu.level <- otu
                otu.level$taxon <- do.call(paste, c(lapply(lvls, function(l) otu[[l]]), sep = "|"))
                otu.level$rank <- lvl
                otu.level2 <- otu.level %>% 
                  group_by(sample, taxon,  rank) %>% 
                  dplyr::summarize(pctseqs = sum(pctseqs)) %>% 
                  ungroup()
                return(otu.level2)
              })
              otu.levels <- bind_rows(otu.list) %>% 
                mutate(taxon = gsub(" ","_", taxon))
            }
            otu.tbl <- otu.levels %>% 
              dcast(sample ~ taxon, value.var = "pctseqs",fill = 0) %>% 
              left_join(samp, by = "sample") %>% 
              select_(.dots = c(keepvars,lazyeval::interp(~everything())))
            if (is.na(subject) | subject != "sample") {
              otu.tbl <- otu.tbl %>% select(-sample)
              }
            tbl <- otu.tbl %>% t()
            write.table(tbl, "lefse.txt", quote = FALSE, sep = "\t", 
                        col.names = FALSE)
            opt.class <- paste("-c", which(keepvars %in% class))
            opt.subclass <- ifelse(is.na(subclass), "", paste("-s", which(keepvars %in% subclass)))
            opt.subject <- ifelse(is.na(subject), "", paste("-u", which(keepvars %in% subject)))
            format.command <- paste("python format_input.py lefse.txt lefse.in",  opt.class, opt.subclass, opt.subject, "-o 1000000")
            system(format.command)
            lefse.command <- paste("python run_lefse.py lefse.in lefse.res", 
                                   "-a", anova.alpha, "-w", wilcoxon.alpha, "-l", lda.cutoff, 
                                   "-e", as.numeric(wilcoxon.within.subclass), "-y", as.numeric(one.against.one), 
                                   "-s", mult.test.correction)
            system(lefse.command)
            print("Wrote lefse.res")
            lefse.out <- read.table("lefse.res", header = FALSE, sep = "\t") %>% 
              rename(taxon = V1, log.max.pct = V2, direction = V3,lda = V4, p.value = V5)
            if (make.lefse.plots) {
              system("python plot_res.py lefse.res lefse_lda.png")
              print("Wrote lefse_lda.png")
              system("python plot_cladogram.py lefse.res lefse_clado.pdf --format pdf")
              print("Wrote lefse_clado.pdf")
            }
            return(lefse.out)
          }


## Example using lefse on CID94 dataset
     library(dplyr)
     library(ggplot2)
     library(yingtools2)

     #load cid94 data
     data("cid94")
     #move to directory where you downloaded the lefse zip, in my case it was in downloads:
     setwd("~/Downloads/nsegata-lefse-e3cabe93a0d1/")
          
     #run the new function on the phyloseq object, specifying class and subclass variable names that must be in your sample_data slot of phyloseq object
     lefse.tbl <- lefse2(cid.phy,class="Consistency")
          
          
     #make a lefse style barplot.. here i filtered for 2 consistencies, big LDA values:
     lefse.tbl %>%
            filter(!is.na(lda),
                   lda>4,
                   direction %in% c("formed stool","liquid")) %>%
            mutate(lda=ifelse(direction=="liquid",-lda,lda)) %>%
            ggplot() +
            geom_bar(aes(x=reorder(taxon,lda),y=lda,fill=direction),color="black",stat="identity") +
            coord_flip()

![](https://github.com/ying14/yingtools2/blob/master/data/CID94_lefse.png)
 