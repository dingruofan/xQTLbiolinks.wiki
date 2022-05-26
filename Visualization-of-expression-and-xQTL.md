**Visualilzation **of eQTL, sQTL, gene expression across tissues.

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



 
