### Examples

> Visualilzation of eQTL, sQTL, gene expression across tissues.

```r
xQTLvisual_eqtl("KIF15")
```

<p align="center">
<img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/7793e6ffaca063635afd2236918c6060.png" alt="eqtl" height=60% width=60%  />
</p>


```r
 genes <- c("FNDC8", "S100Z", "AQP6", "AMOT", "C3orf38", "FOXL1", "COX11", "FCN3", "DDX58", "CFI", "MS4A18", "NUDT13", "HOXA4", "VSX1")
 xQTLvisual_genesExp(genes, tissueSiteDetail="Lung")
```

<p align="center">
<img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/9c8c3aa9d5a42a371910caad89d3a50c.png" alt="plot" height=60% width=60% />
</p>



```r
geneExpTissues <- xQTLvisual_geneExpTissues("TP53",toTissueSite=TRUE)
```

<p align="center">
<img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/1652407865008.png" alt="plot" height=100% width=100% />
</p>



```r
expEqtl <- xQTLvisual_eqtlExp(variantName="rs78378222", gene ="TP53",
                              tissueSiteDetail="Lung")
```

<p align="center">
<img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/1653233488636.png" alt="plot" height=25% width=25% />
</p>



```r
expSqtl <- xQTLvisual_sqtlExp(variantName="chr11_66561248_T_C_b38",variantType="variantId",
                              phenotypeId ="chr11:66348070:66353455:clu_8500:ENSG00000255468.6",
                              tissueSiteDetail="Skin - Sun Exposed (Lower leg)")
```

<p align="center">
<img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/1653233514115.png" alt="plot" height=28% width=28% />
</p>




> **An example of coloclization analysis.**

1. Download and load a summary statistics dataset (GRCH38) from GWAS Catalog:

   ```r
   # http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006572/harmonised/30038396-GCST006572-EFO_0008354.h.tsv.gz
   gwasDF <- fread("D:\\OneDrive\\PC\\PostDoc\\xQTLbiolinks\\30038396-GCST006572-EFO_0008354.h.tsv.gz")
   # extract columns.
   gwasDF<- gwasDF[,.(rsid = hm_rsid, chr=hm_chrom, position=hm_pos, P=p_value, maf=hm_effect_allele_frequency)]
   ```

2. Filter sentinel snps, and convert to GRCH38 if its genome version is GRCH37:
   ```r
   sentinelSnpDF <- xQTLanalyze_getSentinelSnp(gwasDF, 
                                               centerRange=1e4,
                                               genomeVersion="grch38")
   ```

3. Identify trait genes for each sentinel SNPs:

   ```r
   traitsAll <- xQTLanalyze_getTraits(sentinelSnpDF, detectRange=1e4)
   ```
   Totally, [2615] associations between [1103] traits genes and [1617] SNPs are detected
   
4. Download eGenes for the tissue of interest, then get the overlap of eGenes and trait genes to reduce the number of trait genes:

   ```r
   tissueSiteDetail <- "Brain - Cerebellum"
   egeneDF <- xQTLdownload_egene(tissueSiteDetail = tissueSiteDetail) #11240
   ```

   Get the overlap of eGenes and trait genes.
   ```r
   traitsAll <- traitsAll[gencodeId %in% egeneDF$gencodeId] 
   ```
   In total of 341 trait gene left.
   
5. Following three steps of colocalization analysis are encapsulated in one function `xQTLanalyze_coloc`:
   - Retrieved all associations from EBI eQTL catalogue for a specified gene.
   - Merge the data.frame of GWAS and eQTL by rsid.
   - Perform colocalization analysis using coloc package.

   
   Conduct colocalization analysis for each trait gene with this function using a for loop:
   ```r
   colocResultAll <- data.table()
   traitGenes <- unique(traitsAll$geneSymbol)
    for(i in 1:length(traitGenes)){
      colocResult <- xQTLanalyze_coloc(gwasDF, traitGenes[i], tissueSiteDetail=tissueSiteDetail)
      colocResult <- colocResult$coloc_Out_summary
      colocResult$gene <-traitGenes[i]
      colocResultAll <- rbind(colocResultAll, colocResult)
      message(format(Sys.time(), "== %Y-%b-%d %H:%M:%S ")," == Id:",i, "== Gene:",traitGenes[i], " == PP4: ", colocResult$PP.H4.abf)
     }
   ```

6. Visualization of the results. For the potential casual gene (RPS26, PP4=0.998) with the largest value of PP4:

   >prepare data:
   
   ```r
   eqtlAsso <- xQTLdownload_eqtlAllAsso("RPS26", tissueSiteDetail = tissueSiteDetail, withB37VariantId=FALSE)
   gwasDF <- gwasDF[,.(rsid, chrom=paste0("chr",chr), maf, pValue=P, position)]
   eqtlAsso <- eqtlAsso[,.(rsid=snpId, maf, pValue, position=as.numeric(pos))]
   gwasEqtldata <- merge(gwasDF,eqtlAsso,by=c("rsid", "position"), suffixes = c(".gwas",".eqtl"))
   ```
   
   >P-value distribution and comparison of the signals of GWAS and eQTL:
   
   ```r
   p1 <- xQTLvisual_locusCompare( gwasEqtldata[,.(rsid, pValue.eqtl)], 
                                  gwasEqtldata[,.(rsid, pValue.gwas)] )
   ```
   <p align="center">
   <img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/compare.png" alt="plot" height=50% width=50% />
   </p>
   
   >Locuszoom plot of eQTL signals:
   
   ```r
   p_eqtl <- xQTLvisual_locusZoom( gwasEqtldata[,.(rsid, chrom, pos=position, pValue.eqtl)])
   ```
   <p align="center">
   <img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/eqtl.png" alt="plot" height=50% width=50% />
   </p>
   
   >Locuszoom plot of GWAS signals:
   
   ```r
   p_gwas <- xQTLvisual_locusZoom( gwasEqtldata[,.(rsid, chrom, pos=position, pValue.gwas)])
   ```
   <p align="center">
   <img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/gwas.png" alt="plot" height=50% width=50% />
   </p>
   
   >Violin plot of normalized exprssion of eQTL:
   
   ```r
   p_eqtlExp <- xQTLvisual_eqtlExp("rs1131017", "RPS26", tissueSiteDetail = tissueSiteDetail)
   ```
   <p align="center">
   <img src="https://github.com/dingruofan/xQTLbiolinks/blob/master/img/exp.png" alt="plot" height=30% width=30% />
   </p>
   
 
