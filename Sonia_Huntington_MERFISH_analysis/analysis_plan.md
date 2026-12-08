
1. quantifiy the volume size cell across cell type, across cortical layer across conditions. 
2. quantify the distribution of transcripts. across cell types, across cortical layer across conditions. 
    - eventhough we have only have marker genes we check if there is a trend in the of transcripts across the segmented mask. distance from soma order/ nuclus border. 
    - if possible ask for cell mask quantify relative to that. 

### TO-DO:

**Analysis-1**: Sonia paper showed that CAG repeate agrees with the vurnerablity of L5–6 NP and L6b neurons. Test if their is a volume change between these neurons in the control vs HD samples and if it correlates the CAG aggregate.
**Analysis-2**: somatic transcript distbution (especialy HTT transcripts, DNA damage/ repair related genes). Between neurons in the control sample, neuron in HD with CAG repeat, neurons with aggregate. 
    - "To determine whether HTT expression levels are predictive of the differential vulnerability observed across the different neuronal subtypes, we quantified HTT transcript levels per cell in the control cortex. Although expression levels varied across neuronal subtypes, HTT transcript abundance per cell type did not correlate with the degree of neuronal loss observed in HD cortex (ρ = 0.11, p = 0.69) (Figure 2K), suggesting that HTT expression is not a primary determinant of selective vulnerability."
**Analysis-3**: cell soma or cellular transcript change relative to distance from Huntigton inclusions.
    - First, get the centriod of the aggregates based on the values adata.obs[['Agg_x','Agg_y']]
    - using KDTree get the distance of each cell from the nearest aggregate centriod. Have some threshold
    - Then bin the distance and get samples cells from each bin. And quantify their soma size and soma transcript distribution.

NOTE: CAG is also measured in control samples also.

