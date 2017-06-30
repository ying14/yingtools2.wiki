<h2>Working with Phyloseq Objects</h2>  

yingtools2 contains functions to help modify elements of a phyloseq object. [More info on phyloseq here](https://github.com/joey711/phyloseq) 

***

Let's start by loading the data from CID (2012)

     data("cid94")

If we wanted to change the sample table in some way, we can pull it out of the phyloseq object, modify it, and then put it back using the `get.samp` and `set.samp` functions

     sampletable <- get.samp(cid94) %>%
            group_by(Patient_ID) %>%
            mutate(nsamples=n())

     sample_data(cid94) <- set.samp(sampletable)

Now the sample table in the phyloseq object contains a column for number of samples per patient  

The taxonomy table can be manipulated in a similar fashion using `get.tax()` and `set.tax()`
