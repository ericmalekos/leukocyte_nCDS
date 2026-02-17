

## RNA Seq analysis and plots


### Volcano plot
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_LPS/DESeq2_Zeb2os_L_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --top_up=5 \
    --top_down=5 \
    --top_n_padj=10 \
    --plot_title "Zeb2os active CRISPR RNA-seq (+LPS)" \
    --xlim_vals=-6,6 \
    --ylim_vals=0,25 \
    --outdir "." \
    --dpi "1200" \
    --highlight_genes "Zeb2" && \ 
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_N/DESeq2_Zeb2os_N_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --alpha=0.05 \
    --top_up=5 \
    --top_down=5 \
    --plot_title "Zeb2os active CRISPR RNA-seq (no treatment)" \
    --xlim_vals=-6,6 \
    --ylim_vals=0,10 \
    --outdir "." \
    --dpi "1200" \
    --highlight_genes "Zeb2os,Zeb2"

Rscript ../analyses_repo/Rscripts/volcano_plot_RNASeq.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_N/DESeq2_Brip1os_N_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/brip1os_genes.tsv" \
    --top_n_padj=0 \
    --lfc_cutoff=1 \
    --top_up=0 \
    --top_down=0 \
    --plot_title "Brip1os active CRISPR RNA-seq (No treatment)" \
    --xlim_vals=-7,7 \
    --ylim_vals=0,25 \
    --outdir "." \
    --dpi "1200" \
    --highlight_genes "Brip1os" \
    --point_size=0.75 && \
Rscript ../analyses_repo/Rscripts/volcano_plot_RNASeq.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_LPS/DESeq2_Brip1os_L_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/brip1os_genes.tsv" \
    --top_n_padj=0 \
    --lfc_cutoff=1 \
    --top_up=0 \
    --top_down=0 \
    --plot_title "Brip1os active CRISPR RNA-seq (LPS)" \
    --xlim_vals=-8,8 \
    --ylim_vals=0,40 \
    --outdir "." \
    --dpi "1200" \
    --highlight_genes "Brip1os" \
    --point_size=0.75

"Brip1os,Slc20a1,Il6,Tnf,Ccl2,Il1a,Il1b,Nfkb1,Rela,Nfkb2,Il10,Il4"

Pathways present (n=8): ECM organization | Cell cycle | Prog. cell death | IL signaling | MAPK cascade | IFN signaling | MHCI presentation | Fatty acid metabolism

    # A tibble: 9 × 5
    label                 color_in_tsv tsv_valid color_in_scale scale_valid
    <chr>                 <chr>        <lgl>     <chr>          <lgl>      
    1 Cytokine signaling    #DB72FB      TRUE      #DB72FB        TRUE       
    2 Carb metabolism       #00BA38      TRUE      #00BA38        TRUE       
    3 ECM organization      #93AA00      TRUE      #93AA00        TRUE       
    4 Cell cycle            #F8766D      TRUE      #F8766D        TRUE       
    5 DSB repair            #619CFF      TRUE      #619CFF        TRUE       
    6 MAPK cascade          #FF61C3      TRUE      #FF61C3        TRUE       
    7 Transcription         #00C19F      TRUE      #00C19F        TRUE       
    8 MHCI presentation     #00B9E3      TRUE      #00B9E3        TRUE       
    9 Fatty acid metabolism #D39200      TRUE      #D39200        TRUE       
    Genes passing cutoffs (padj < 0.05, |log2FC| >= 1) per pathway:
    Cell cycle                     : up=39, down=163 (total=202)
    Transcription                  : up=33, down=111 (total=144)
    MHCI presentation              : up=22, down=54 (total=76)
    Carb metabolism                : up=44, down=21 (total=65)
    Cytokine signaling             : up=18, down=41 (total=59)
    MAPK cascade                   : up=26, down=33 (total=59)
    ECM organization               : up=29, down=9 (total=38)REACTOME_POST_TRANSLATIONAL_PROTEIN_MODIFICATION.v2025.1.Mm.gmt
    Fatty acid metabolism          : up=20, down=12 (total=32)
    DSB repair                     : up=2, down=16 (total=18)




Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_LPS/DESeq2_ENSMUSG00000120992_L_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/D17H_genes.tsv" \
    --top_n_padj=5 \
    --top_up=6 \
    --top_down=3 \
    --plot_title "D17H active CRISPR RNA-seq (+LPS)" \
    --xlim_vals=-6,6 \
    --ylim_vals=0,12 \
    --outdir "." \
    --dpi "1200" \
    --point_size=1.2 && \
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_N/DESeq2_ENSMUSG00000120992_N_vs_V14-V15-V16.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/D17H_genes.tsv" \
    --top_n_padj=5 \
    --top_up=6 \
    --top_down=3 \
    --plot_title "D17H active CRISPR RNA-seq (no treatment)" \
    --xlim_vals=-6,6 \
    --ylim_vals=0,12 \
    --outdir "." \
    --dpi "1200" \
    --point_size=1.2


Rscript ../analyses_repo/Rscripts/volcano_plot_RNASeq.R     --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_N/DESeq2_ENSMUSG00000120992_N_vs_V14-V15-V16.tsv"     --top_n_padj=25     --lfc_cutoff=1     --top_up=0     --top_down=0     --plot_title "D17H active CRISPR RNA-seq (No treatment)"     --xlim_vals=-5,5     --ylim_vals=0,8    --dpi "1200"     --point_size=0.75     --outdir d17h --highlight_genes "ENSMUSG00000120992" && \
Rscript ../analyses_repo/Rscripts/volcano_plot_RNASeq.R     --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_active_CRISPR/DESeq2_results_LPS/DESeq2_ENSMUSG00000120992_L_vs_V14-V15-V16.tsv"     --top_n_padj=25     --lfc_cutoff=1     --top_up=0     --top_down=0     --plot_title "D17H active CRISPR RNA-seq (LPS)"     --xlim_vals=-5,5     --ylim_vals=0,8    --dpi "1200"     --point_size=0.75     --outdir d17h --highlight_genes "ENSMUSG00000120992"




Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP1_LPS_vs_NTE-NTL-NTM.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --top_n_padj=10 \
    --plot_title "Zeb2os CRISPRi Promoter 1 RNA-seq (+LPS)" \
    --xlim_vals=-4,4 \
    --ylim_vals=0,15 \
    --top_up=3 \
    --top_down=3 \
    --outdir "." \
    --highlight_genes "Zeb2os,Zeb2" \
    --dpi "1200" && \
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP2_LPS_vs_NTE-NTL-NTM.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --top_n_padj=10 \
    --top_up=3 \
    --top_down=3 \
    --plot_title "Zeb2os CRISPR Promoter 2 RNA-seq (+LPS)" \
    --xlim_vals=-4,4 \
    --ylim_vals=0,15 \
    --outdir "." \
    --highlight_genes "Zeb2os,Zeb2" \
    --dpi "1200"  && \
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_CRISPRi/DESeq2_results_U/DESeq2_Zeb2osP1_U_vs_NTE-NTL-NTM.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --top_n_padj=12 \
    --plot_title "Zeb2os CRISPRi Promoter 1 RNA-seq (no treatment)" \
    --xlim_vals=-4,4 \
    --ylim_vals=0,10 \
    --outdir "." \
    --highlight_genes "Zeb2os,Zeb2" \
    --dpi "1200"  && \
Rscript ../analyses_repo/Rscripts/volcano_plot.R \
    --res_fp "/home/eric/Projects/sORFs/FinalAnalysis/RNA_Seq_CRISPRi/DESeq2_results_U/DESeq2_Zeb2osP2_U_vs_NTE-NTL-NTM.tsv" \
    --path_label_tsv "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/Genesets/zeb2os_genes.tsv" \
    --top_n_padj=12 \
    --plot_title "Zeb2os CRISPRi Promoter 2 RNA-seq (no treatment)" \
    --xlim_vals=-3,3 \
    --ylim_vals=0,8 \
    --outdir "." \
    --dpi "1200" \
    --highlight_genes "Zeb2os,Zeb2"








./analyses_repo/Pyscripts/intersect_gene_tsv.py \
RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP1_up.tsv \
RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP2_up.tsv \
RNA_Seq_active_CRISPR/DESeq2_results_LPS/Zeb2os_up.tsv

DESeq2_Zeb2osP1_up: intersection = 21 / 275  (fraction=0.0764, 7.6%)
DESeq2_Zeb2osP2_up: intersection = 21 / 197  (fraction=0.1066, 10.7%)
Zeb2os_up: intersection = 21 / 610  (fraction=0.0344, 3.4%)
gene	log2FC_DESeq2_Zeb2osP1_up	padj_DESeq2_Zeb2osP1_up	log2FC_DESeq2_Zeb2osP2_up	padj_DESeq2_Zeb2osP2_up	log2FC_Zeb2os_up	padj_Zeb2os_up
AI987944	0.741968202146369	0.0406693148327625	0.748828971176252	0.0233109107120269	0.938408510906852	0.0165474745386339
Ankrd33b	0.649560275187164	0.0232907208442313	0.765218831894079	0.0064791183146314	1.31105795827331	0.0490412788046338
Btg2	1.16955891132589	0.0013230366153761	0.882558266241045	0.0297923753913954	1.2150079147843	0.0078659721733164
Card14	1.11472039583929	1.38597404802303e-05	0.82351924645001	3.44216030713422e-06	1.50161123563206	6.15818368679148e-06
Cdk6	0.894971917582204	0.0023671782524422	0.81787446501382	0.0007191305056262	0.911005995596411	0.0007057223484699
Eps8	0.527862177985471	0.00407401970088	0.563902922627879	0.0046515808190397	2.17951673772257	1.97092944818629e-15
Galnt3	0.689203437161173	0.0294892514198119	0.682123252032064	0.0442732431220423	1.84806195536168	0.0436914330716385
Gbp8	2.27097537670014	0.0201938043376024	2.02089537428564	0.043493272442658	2.47248439471973	5.504695325885939e-18
Gvin-ps7	0.699592025119041	0.0047870210039219	0.611846006207347	0.0094829571897603	1.12821088574365	0.0002069500794159
Ier5	0.694806171948919	0.0009128440632214	0.577721187984707	0.0129533878576494	0.737903964475289	0.0003121184762718
Ifi207	0.528194909362352	0.0146959094056332	0.496007009380441	0.0120436138686141	0.703679513939324	0.0278032101995774
Man2a2	0.775491541127844	0.0009833883614671	0.57952168797825	0.0063711490235412	0.660952685588762	0.0069383244615677
Nfat5	0.630402264216314	0.0002147162982988	0.550007679010481	0.0011057083760643	0.934133626742092	1.78948983559101e-05
Nfil3	0.641834390490838	0.021995723737668	0.75279633330757	0.0025352756686361	0.924386805765591	0.0003404180505901
Ppp1r13l	1.03623427023606	0.0103842731079378	1.05179582709063	0.0462949037220681	1.37137233484829	4.14701137245434e-05
Tle3	0.509167252832787	0.0197817174270483	0.601727495660031	0.0045355456182705	0.600289855768458	0.0030857110466904
Tlr9	0.876981100930126	0.0169539949534364	1.01262904543215	0.0021848782314783	0.868481398996586	0.0263282246545194
Trib3	1.27904778726058	0.0001867801626202	1.44707056487893	2.80460796254783e-06	1.48839139813084	6.4082119493774995e-12
Vav3	0.773445048408023	0.0044954887774688	0.692891310715673	0.0160078366381646	0.840343555781289	0.0191714401654074
Vps13a	0.602166305570383	0.0195387190332803	0.599403841752822	0.0176644164473424	0.599949718244338	0.0411701943536428
Zswim4	0.838357420756189	0.0443015660345745	0.941390231978268	0.017808021380489	0.931913297971007	0.0002428496516714

./analyses_repo/Pyscripts/intersect_gene_tsv.py \
RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP1_down.tsv \
RNA_Seq_CRISPRi/DESeq2_results_LPS/DESeq2_Zeb2osP2_down.tsv \
RNA_Seq_active_CRISPR/DESeq2_results_LPS/Zeb2os_down.tsv

DESeq2_Zeb2osP1_down: intersection = 18 / 148  (fraction=0.1216, 12.2%)
DESeq2_Zeb2osP2_down: intersection = 18 / 105  (fraction=0.1714, 17.1%)
Zeb2os_down: intersection = 18 / 676  (fraction=0.0266, 2.7%)
gene	log2FC_DESeq2_Zeb2osP1_down	padj_DESeq2_Zeb2osP1_down	log2FC_DESeq2_Zeb2osP2_down	padj_DESeq2_Zeb2osP2_down	log2FC_Zeb2os_down	padj_Zeb2os_down
Acp2	-0.590434529391501	0.0120781232424913	-0.511619673703482	0.0009570044938842	-0.623153595244405	0.0065382116685317
Aopep	-0.658979997929515	0.0126097268839463	-0.56034495437814	0.0394152065193762	-0.708207184774325	0.0107499019893316
Cd302	-0.651150439209858	0.0012036595223544	-0.578115748449268	6.37479606532938e-05	-1.06793528768645	1.2437969375998602e-09
Cpd	-0.995115178985882	4.84759639291906e-08	-0.685715374885171	1.9605680991147e-12	-1.16480103886228	3.25217220707313e-06
Dcbld2	-0.999986515907313	0.0016060757083064	-0.679753123558918	0.0168461453381729	-0.828493815189786	0.0077202897730014
Fam102b	-0.686495937328168	0.0005690391886792	-0.622970730260104	0.0003544805410886	-3.33727800100379	3.3435687078866e-51
Fam174a	-0.566017559821809	0.0068881401404485	-0.506609739174157	0.0145085752328362	-0.792975088394425	0.0018081036881528
Fam20c	-0.781359476288539	0.0001703030354538	-0.632684660994104	4.41440761445146e-07	-1.81131307765564	2.27481444382383e-16
Igsf6	-0.73859583447486	8.69189473462921e-05	-0.560781977393502	2.13318719157983e-06	-1.74839768707602	3.1482851682945097e-30
Il1b	-0.910037279928175	0.0150415060342873	-1.03309928097532	0.0023446850807093	-2.65305791543866	1.65987141650971e-14
Iqgap2	-0.557683363933466	0.0395757097858888	-0.528043170478492	0.0462949037220681	-0.797749889414432	0.0104874545238946
Ppp1r12b	-0.86396730214172	6.45226791465535e-05	-0.845344892826045	9.73522348425619e-06	-1.77900063016697	1.84464774138642e-26
Rab32	-1.17883020397841	3.04316717368503e-23	-1.13487358925441	4.65995724599652e-32	-0.631232096964297	0.0008756414557904
Rcn1	-0.683456939819642	0.0021516370292685	-0.568128349739744	0.0174283915344017	-0.643599250562248	0.0062151007717481
Rhoq	-0.72901918046536	0.0005041832569328	-0.567501402929451	6.15230735948619e-06	-1.29836363896261	2.17056535131375e-14
Selenop	-0.671927322563393	0.0004442937372696	-0.584011791372028	9.14120715095769e-05	-0.813625883390908	0.0139742243174001
Slfn2	-0.804543711808045	9.88270006598621e-05	-0.609737304914122	3.7255161330513e-05	-0.543827502274215	0.0054312388100037
Usp25	-0.658603100996532	1.61626735861804e-05	-0.623125769377416	6.26900562731046e-07	-0.79873231283362	0.000358575947685
Shared genes across 3 file(s): 18



    ./analyses_repo/Pyscripts/intersect_gene_tsv.py \
    RNA_Seq_CRISPRi/DESeq2_results_U/Zeb2osP1_U_up.tsv \
    RNA_Seq_CRISPRi/DESeq2_results_U/Zeb2osP2_U_up.tsv \
    RNA_Seq_active_CRISPR/DESeq2_results_N/Zeb2os_up.tsv

    Zeb2osP1_U_up: intersection = 0 / 336  (fraction=0.0000, 0.0%)
    Zeb2osP2_U_up: intersection = 0 / 33  (fraction=0.0000, 0.0%)
    Zeb2os_up: intersection = 0 / 79  (fraction=0.0000, 0.0%)
    gene	log2FC_Zeb2osP1_U_up	log2FC_Zeb2osP2_U_up	log2FC_Zeb2os_up	padj_Zeb2osP1_U_up	padj_Zeb2osP2_U_up	padj_Zeb2os_up

    ./analyses_repo/Pyscripts/intersect_gene_tsv.py \
    RNA_Seq_CRISPRi/DESeq2_results_U/Zeb2osP1_U_down.tsv \
    RNA_Seq_CRISPRi/DESeq2_results_U/Zeb2osP2_U_down.tsv \
    RNA_Seq_active_CRISPR/DESeq2_results_N/Zeb2os_down.tsv

    Zeb2osP1_U_down: intersection = 0 / 197  (fraction=0.0000, 0.0%)
    Zeb2osP2_U_down: intersection = 0 / 14  (fraction=0.0000, 0.0%)
    Zeb2os_down: intersection = 0 / 70  (fraction=0.0000, 0.0%)
    gene	log2FC_Zeb2osP1_U_down	log2FC_Zeb2osP2_U_down	log2FC_Zeb2os_down	padj_Zeb2osP1_U_down	padj_Zeb2osP2_U_down	padj_Zeb2os_down





## Heatmap figures
### Neutrophil
./Pyscripts/subset_price_by_gse.py \
--input /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/price_final.tsv \
--gse GSE22004 \
--out-prefix /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Neutrophil/ \
--top-protein 20 \
--top-lnc 13



Rscript ./Rscripts/RNAQuant.R \
--root /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Neutrophil/ \
--tx2gene tx2geneM31Comp.tsv \
--outdir /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Neutrophil/ \
--batch_correction TRUE \
--aggregate_reps TRUE \
--rep_agg_fun mean \
--min_reps_for_agg 2 \
--genes_pro /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Neutrophil.protein_coding_genes.txt \
--genes_lnc /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Neutrophil.lncRNA_genes.txt \
--q_low 0.05 \
--q_high 0.95



### DCs

./Pyscripts/subset_price_by_gse.py \
--input /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/price_final.tsv \
--gse GSE74139 \
--out-prefix /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/DC/ \
--top-protein 21 \
--top-lnc 15



Rscript ./Rscripts/RNAQuant.R \
  --root /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Dendritic_Cells/ \
  --tx2gene tx2geneM31Comp.tsv \
  --outdir /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Dendritic_Cells/ \
  --batch_correction TRUE \
  --aggregate_reps TRUE \
  --rep_agg_fun mean \
  --min_reps_for_agg 2 \
  --genes_pro /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/DC.protein_coding_genes.txt \
  --genes_lnc /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/DC.lncRNA_genes.txt


### Macrophage

./Pyscripts/subset_price_by_gse.py \
--input /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/price_final.tsv \
--gse GSE120762 \
--out-prefix /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Macrophage/ \
--top-protein 20 \
--top-lnc 15


Rscript ./Rscripts/RNAQuant.R \
  --root /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Macrophage/ \
  --tx2gene /home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/tx2geneM31Comp.tsv \
  --outdir /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Macrophage/ \
  --batch_correction TRUE \
  --aggregate_reps TRUE \
  --rep_agg_fun mean \
  --min_reps_for_agg 2 \
  --genes_pro /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Macrophage.protein_coding_genes.txt \
  --genes_lnc /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/Macrophage.lncRNA_genes.txt

  PRJNA482293


### T Cell, CD4 only

./Pyscripts/subset_price_by_gse.py \
--input /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/price_final.tsv \
--gse GSE83351 \
--out-prefix /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/TCell/ \
--top-protein 21 \
--top-lnc 15


Rscript ./Rscripts/RNAQuant.R \
  --root /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/T_Cells/ \
  --tx2gene tx2geneM31Comp.tsv \
  --outdir /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/T_Cells/ \
  --batch_correction TRUE \
  --aggregate_reps TRUE \
  --rep_agg_fun mean \
  --min_reps_for_agg 2 \
  --genes_pro /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/TCell.protein_coding_genes.txt \
  --genes_lnc /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/TCell.lncRNA_genes.txt


### B Cell

./Pyscripts/subset_price_by_gse.py \
--input /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/price_final.tsv \
--gse GSE62134 \
--out-prefix /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/B_Cells/ \
--top-protein 20 \
--top-lnc 15


Rscript ./Rscripts/RNAQuant.R \
  --root /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/B_Cells/ \
  --tx2gene tx2geneM31Comp.tsv \
  --outdir /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/B_Cells/ \
  --batch_correction TRUE \
  --aggregate_reps TRUE \
  --rep_agg_fun mean \
  --min_reps_for_agg 2 \
  --genes_pro /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/B_Cells.protein_coding_genes.txt \
  --genes_lnc /home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/B_Cells.lncRNA_genes.txt










Rscript ./analyses_repo/Rscripts/deseq_tf_annotate_and_enrich.R \
--input RNA_Seq_active_CRISPR/DESeq2_results_LPS/DESeq2_Brip1os_KO_LPS.tsv \
--out_prefix RNA_Seq_active_CRISPR/DESeq2_results_LPS/TF_analysis/
