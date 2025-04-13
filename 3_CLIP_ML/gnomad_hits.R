library(tidyverse)
mut = bind_rows(
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2D.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="EIF2D"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2S2.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="EIF2S2"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2B5.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="EIF2B5"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF3J.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="EIF3J"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS19.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="RPS19"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPL29.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="RPL29"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS3A.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="RPS3A"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPL35A.all.mut.txt",col_names=c("mut_name","mut_score")) %>% mutate(rbp ="RPL35A")
	)

seq = bind_rows(
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2D.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="EIF2D"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2S2.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="EIF2S2"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF2B5.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="EIF2B5"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/EIF3J.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="EIF3J"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS19.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="RPS19"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPL29.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="RPL29"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS3A.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="RPS3A"),
	read_tsv("/home/eboyle/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPL35A.all.seq.txt",col_names=c("name","seq_score")) %>% mutate(rbp ="RPL35A")
	)

ref = bind_rows(
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/EIF2D/all.seq.tsv") %>% mutate(rbp ="EIF2D"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/EIF2S2/all.seq.tsv") %>% mutate(rbp ="EIF2S2"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/EIF2B5/all.seq.tsv") %>% mutate(rbp ="EIF2B5"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/EIF3J/all.seq.tsv") %>% mutate(rbp ="EIF3J"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/RPS19/all.seq.tsv") %>% mutate(rbp ="RPS19"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/RPL29/all.seq.tsv") %>% mutate(rbp ="RPL29"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/RPS3A/all.seq.tsv") %>% mutate(rbp ="RPS3A"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/gnomad/RPL35A/all.seq.tsv") %>% mutate(rbp ="RPL35A")
	)

mw = bind_rows(
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/EIF2D.tsv") %>% mutate(rbp ="EIF2D"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/EIF2S2.tsv") %>% mutate(rbp ="EIF2S2"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/EIF2B5.tsv") %>% mutate(rbp ="EIF2B5"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/EIF3J.tsv") %>% mutate(rbp ="EIF3J"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/RPS19.tsv") %>% mutate(rbp ="RPS19"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/RPL29.tsv") %>% mutate(rbp ="RPL29"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/RPS3A.tsv") %>% mutate(rbp ="RPS3A"),
	read_tsv("/home/eboyle/y3/encode/pipeline/function/mw_annotations/RPL35A.tsv") %>% mutate(rbp ="RPL35A")
	)

permuted_lm_data = bind_rows(
	read_tsv("gnomad/data/EIF2D.permuted_data.tsv") %>% mutate(rbp ="EIF2D"),
	read_tsv("gnomad/data/EIF2S2.permuted_data.tsv") %>% mutate(rbp ="EIF2S2"),
	read_tsv("gnomad/data/EIF2B5.permuted_data.tsv") %>% mutate(rbp ="EIF2B5"),
	read_tsv("gnomad/data/EIF3J.permuted_data.tsv") %>% mutate(rbp ="EIF3J"),
	read_tsv("gnomad/data/RPS19.permuted_data.tsv") %>% mutate(rbp ="RPS19"),
	read_tsv("gnomad/data/RPL29.permuted_data.tsv") %>% mutate(rbp ="RPL29"),
	read_tsv("gnomad/data/RPS3A.permuted_data.tsv") %>% mutate(rbp ="RPS3A"),
	read_tsv("gnomad/data/RPL35A.permuted_data.tsv") %>% mutate(rbp ="RPL35A")
	)

# permuted_lm_data = lapply(seq(5000), function(i)
# 	ref %>% filter(rbp == "EIF2S2") %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw) %>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% transmute(gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta)  %>% group_by(freq) %>% mutate(sample_name = sample(gene_name)) %>% group_by(sample_name) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")) %>% as.numeric) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2]) 
# 	) %>% bind_rows
ecdf_data = permuted_lm_data %>% filter(!is.na(beta)) %>% group_by(rbp,sample_name) %>% do(ecdf = ecdf(.$beta))

var_data = ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw) %>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% distinct(chr,pos,strand,alt,gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta,rbp) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")))
# write_tsv(var_data, "gnomad/data/all.var_data.tsv")
# write_tsv(permuted_lm_data, "gnomad/data/EIF2S2.permuted_data.tsv")

# var_data = bind_rows(
# 	read_tsv("gnomad/data/EIF2D.var_data.tsv") %>% mutate(rbp ="EIF2D"),
# 	read_tsv("gnomad/data/EIF2S2.var_data.tsv") %>% mutate(rbp ="EIF2S2"),
# 	read_tsv("gnomad/data/EIF2B5.var_data.tsv") %>% mutate(rbp ="EIF2B5"),
# 	read_tsv("gnomad/data/EIF3J.var_data.tsv") %>% mutate(rbp ="EIF3J"),
# 	read_tsv("gnomad/data/RPS19.var_data.tsv") %>% mutate(rbp ="RPS19"),
# 	read_tsv("gnomad/data/RPL29.var_data.tsv") %>% mutate(rbp ="RPL29"),
# 	read_tsv("gnomad/data/RPS3A.var_data.tsv") %>% mutate(rbp ="RPS3A"),
# 	read_tsv("gnomad/data/RPL35A.var_data.tsv") %>% mutate(rbp ="RPL35A")
# 	) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")))

q_data = var_data %>% group_by(rbp, gene_name) %>% mutate(freq = as.numeric(freq)) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2])  %>% inner_join(ecdf_data %>% rename(gene_name = sample_name)) %>% rowwise %>% mutate(p = pmax(1 - ecdf(beta),1/10000)) %>% group_by(rbp) %>% mutate(q = p.adjust(p,"fdr")) %>% arrange(p)
# signal_names = q_data %>% filter(p < 0.001) %>% select(rbp,gene_name)

# Does not seem much faster - sampling is probably the slow part
# repermuted_lm_data = lapply(seq(10), function(i)
# 	var_data  %>% group_by(rbp,freq) %>% mutate(sample_name = sample(gene_name)) %>% inner_join(signal_names) %>% group_by(rbp, sample_name) %>% mutate(freq = freq %>% as.numeric) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2]) 
# 	) %>% bind_rows


rbp_order = q_data %>% mutate(Significance = ifelse(q < 0.1, "q < 10%", "NS")) %>% group_by(Significance,rbp) %>% summarize(n=n(), beta = mean(beta)) %>% filter(Significance !="NS") %>% arrange(beta) %>% pull(rbp)
slope_data = mw %>% group_by(gene_name,feature_type_top,gene_type_top) %>% count(sort=TRUE) %>% group_by(gene_name) %>% filter(row_number() == 1) %>% inner_join(q_data %>% filter(q < 0.1) %>% select(-ecdf)) %>% 
	mutate(`RBP preference` = "Small ncRNA") %>%
	mutate(`RBP preference` = replace(`RBP preference`,feature_type_top == "UTR3", "3' UTR")) %>%
	mutate(`RBP preference` = replace(`RBP preference`,feature_type_top == "SS5_ADJ", "Splice site")) %>%
	mutate(`RBP preference` = replace(`RBP preference`,grepl("CDS_START|UTR5", feature_type_top), "5' UTR")) %>%
	mutate(`RBP preference` = replace(`RBP preference`,grepl("EXON_MRNA|EXON_LNCRNA", feature_type_top)| grepl("pseudo",gene_type_top), "Other exon")) %>%
	mutate(`RBP preference` = replace(`RBP preference`,feature_type_top == "INTRON", "Intron")) %>%
	mutate(`RBP preference` = replace(`RBP preference`,feature_type_top == "CDS", "CDS")) %>%
	mutate(`RBP preference` = factor(`RBP preference`, levels = c("5' UTR", "CDS", "3' UTR", "Splice site","Intron","Other exon", "Small ncRNA"))) %>%
	mutate(rbp = factor(rbp, levels = rbp_order)) %>%
	mutate(title="Constrained binding")
pdf("figures/gnomad_hit_slopes2.pdf", height = 2.95,width = 1.9)
ggplot(slope_data, aes(rbp,beta,color = `RBP preference`)) + theme_bw(base_size = 7) + geom_quasirandom(size = 1.4, stroke=0) +
scale_color_manual(values = samba_colors[c(1,2,3,4,5,7,9)]) + coord_flip() + xlab("CLIP") + ylab("Relative constraint (b)") +
theme(legend.position = "top",strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm"), panel.grid = element_blank(),axis.text.x = element_text(angle = 0)) +
geom_text_repel(data= filter(slope_data, gene_name %in% c("LAMP1","MAN1B1","GRSF1","RPL5")), aes(label = gene_name), color = "black",min.segment.length=0,stroke=0, size = 2.4) + #
facet_wrap(~title) 
dev.off()
# constraint_data = read_tsv("gnomad.v2.1.1.lof_metrics.by_gene.txt")
# About half of genes have LOF OE < 0.5
q_data %>% inner_join(mw %>% group_by(gene_name,feature_type_top) %>% count(name="feature_count")) %>% mutate(Significance = ifelse(q < 0.1, "q < 10%", "NS")) %>% group_by(rbp, Significance, feature_type_top) %>% summarize(feature_sum = sum(feature_count))
q_data %>% inner_join(mw %>% group_by(gene_name,feature_type_top) %>% count(name="feature_count")) %>% mutate(Significance = ifelse(q < 0.1, "q < 10%", "NS")) %>% group_by(rbp, Significance, feature_type_top) %>% summarize(feature_sum = sum(feature_count)) %>% filter(rbp == "RPS3A") %>% pivot_wider(names_from=Significance,values_from = feature_sum,values_fill = 0) %>% mutate(r = `q < 10%` / NS / sum(`q < 10%`) *sum(NS)) %>% arrange(NS %>% desc)
q_data %>% inner_join(mw %>% group_by(gene_name,feature_type_top) %>% count(name="feature_count")) %>% group_by(rbp) %>% mutate(feature_count = feature_count / sum(feature_count)) %>% mutate(Significance = ifelse(q < 0.1, "q < 10%", "NS")) %>% group_by(rbp, Significance, feature_type_top) %>% summarize(feature_sum = sum(feature_count)) %>% pivot_wider(names_from=Significance,values_from = feature_sum,values_fill = 0) %>% mutate(r = `q < 10%` / NS / sum(`q < 10%`) *sum(NS))

fisher_data = mw %>% group_by(gene_name) %>% summarize(CDS=grepl("CDS",feature_types),UTR5 = grepl("UTR5|CDS_START",feature_types),INTRON=grepl("INTRON|SS",feature_types)) %>% pivot_longer(-gene_name,names_to="feature",values_to="bound") %>%
	inner_join(q_data) %>% mutate(Significance = ifelse(q < 0.1, "q < 10%", "NS"))  %>% group_by(rbp,feature,bound,Significance) %>% count %>% group_by(rbp,feature) %>% filter(n() == 4) %>% summarize(fisher.test(matrix(n,nrow=2)) %>% (broom::tidy)) %>% mutate(rbp = factor(rbp, levels = c("EIF2B5","RPL29","EIF3J","RPL35A","RPS19","RPS3A","EIF2S2")))
	 EIF2B5 EIF2S2  EIF3J  RPL29 RPL35A  RPS19  RPS3A 

pdf("figures/gnomad_fisher_heat.pdf",height = 1.4, width = 2.8)
ggplot(fisher_data %>% filter(!rbp %in% c("EIF2S2","RPS3A")) %>% mutate(Significance = ifelse(p.value < 0.05, "p < 0.05", "NS")), aes(rbp, feature, fill = log2(estimate))) + theme_bw(base_size = 7) +
geom_tile() + scale_fill_gradientn("L2OR", colors=RColorBrewer::brewer.pal(7,"RdBu") %>% rev,limits = c(-5,5)) + 
#scale_color_manual(values = c(NA,"black")) +
geom_text(label = "*", data = fisher_data %>% filter(p.value < 0.05) %>% filter(!rbp %in% c("EIF2S2","RPS3A")), size = 2.8) +
theme(legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm"), panel.grid= element_blank()) + xlab("CLIP") + ylab("Region under contraint")
dev.off()

#slope_data %>% inner_join(distinct(mw,gene_name,gene_id)) %>% transmute(clip=rbp,gene_name,gene_id,principal_element = `RBP preference`,beta,p,q)  %>% arrange(q) %>% write_tsv("constrained_binding_table.tsv")
#fisher_data %>% filter(!rbp %in% c("EIF2S2","RPS3A")) %>% mutate(Significance = ifelse(p.value < 0.05, "p < 0.05", "NS")) %>% arrange(p.value %>% desc) %>% write_tsv("constrained_fisher_table.tsv")