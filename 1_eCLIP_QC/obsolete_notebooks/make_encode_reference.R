library(tidyverse)
set.seed(400)
h_win = read_tsv("all_reproducible_windows.HepG2.skipper.bed", col_names = c("chrom","start","end","name","score","strand","q_1","q_2","rbp","cells"))
k_win = read_tsv("all_reproducible_windows.K562.skipper.bed", col_names = c("chrom","start","end","name","score","strand","q_1","q_2","rbp","cells"))
k_ann = read_tsv("/projects/ps-yeolab3/eboyle/encode/pipeline/05_20220720/gencode.v38.annotation.k562_totalrna.gt1.tiled_partition.features.tsv.gz")
h_ann = read_tsv("/projects/ps-yeolab3/eboyle/encode/pipeline/05_20220720/gencode.v38.annotation.hepg2_totalrna.gt1.tiled_partition.features.tsv.gz")
h_re = read_tsv("all_reproducible_re.HepG2.skipper.tsv")
k_re = read_tsv("all_reproducible_re.K562.skipper.tsv")
blacklist = read_tsv("encode3_eclip_blacklist.bed", col_names = c("chrom","start","end","name","score","strand"))
repeats = read_tsv("/projects/ps-yeolab3/eboyle/encode/pipeline/05_20220720/repeatmasker.grch38.sort.unique.bed.gz", col_names = c("chr","start","end","name","score","strand","repeat_name","repeat_class","repeat_family","gc"))
re_ann = bind_rows(h_re, k_re) %>% mutate(id = paste0(rbp,":", substr(cells,1,1))) %>% inner_join(distinct(repeats, repeat_name, repeat_class,repeat_family))

simplify_window_data = function(df) {
	df %>% mutate(
		feature = paste0(transcript_type_top,":",feature_type_top),
		feature = ifelse(grepl("Y_RNA|^RNY", gene_name), "Y_RNA", feature),
		feature = ifelse(grepl("^7SK$|^RN7SK", gene_name), "7SK", feature),
		feature = ifelse(chrom == "chrM", "Mt_RNA", feature),
		feature = ifelse(gene_type_top == "snRNA", "snRNA", feature),
		feature = ifelse(gene_type_top == "snoRNA", "snoRNA", feature),
		feature = ifelse(gene_type_top == "rRNA", "rRNA", feature)
	)
}
simplify_re_data = function(df) {
	filter(df, simple == "element", enrichment_l2or_mean > 2.5) %>% mutate(
		feature = replace(repeat_name, repeat_class == "snRNA", "snRNA"),
		feature = replace(feature, grepl("^HY[0-9]$", repeat_name), "Y_RNA"),
		feature = replace(feature, repeat_class == "tRNA", "tRNA"),
		feature = replace(feature, repeat_family == "L1", "L1"),
		feature = replace(feature, repeat_family == "Alu", "Alu"),
		feature = replace(feature, repeat_family == "L1_AS", "Antisense_L1"),
		feature = replace(feature, repeat_family == "Alu_AS", "Antisense_Alu"),
		feature = replace(feature, repeat_class == "LTR", "LTR"),
		feature = replace(feature, repeat_name == "7SK", "7SK"),
		feature = replace(feature, repeat_class == "LINE" & repeat_family != "L1", "Misc_LINE"),
		feature = replace(feature, !feature %in% c("snRNA","Y_RNA","tRNA","L1","Alu","Antisense_L1","Antisense_Alu","LTR","7SK","Misc_LINE"), "Other_RE")
	)
}

win_features = bind_rows(
		h_ann %>% select(name,feature_type_top,gene_type_top,transcript_type_top,gene_name) %>% inner_join(h_win,.) %>% anti_join(blacklist %>% select(chrom,start,end)) %>% simplify_window_data %>% group_by(id = paste0(rbp, ":", substr(cells,1,1)),feature) %>% count(name="value"),
		k_ann %>% select(name,feature_type_top,gene_type_top,transcript_type_top,gene_name) %>% inner_join(k_win,.) %>% anti_join(blacklist %>% select(chrom,start,end)) %>% simplify_window_data %>% group_by(id = paste0(rbp, ":", substr(cells,1,1)),feature) %>% count(name="value")
	) %>% group_by(feature) %>% filter(n() >= 20) %>% ungroup 
re_features = simplify_re_data(re_ann) %>% group_by(id, feature)  %>% tally(name = "value")  %>% ungroup

encode_summary_data = bind_rows(win_features,re_features) %>% group_by(feature) %>% summarize(global_count = sum(value)) %>% ungroup %>% mutate(global_fraction = global_count / sum(global_count))
encode_clip_data = bind_rows(win_features,re_features) %>% group_by(id, feature) %>% summarize(clip_count = sum(value)) %>% pivot_wider(names_from="id",values_from="clip_count", feature) %>% pivot_longer(names_to="id",values_to="clip_count", -feature) %>% inner_join(encode_summary_data) %>% mutate(clip_count = replace(clip_count, is.na(clip_count),global_fraction[is.na(clip_count)])) %>% select(id,feature,clip_count,global_fraction)
encode_enrichment_data = encode_clip_data %>% group_by(id) %>% mutate(clip_fraction = clip_count / sum(clip_count), entropy_contribution = log2(clip_fraction / global_fraction) * clip_fraction) %>% arrange(entropy_contribution %>% desc)
encode_enrichment_dist = encode_enrichment_data %>% ungroup %>% pivot_wider(values_from = "entropy_contribution",names_from="id",feature) %>% column_to_rownames("feature") %>% cor(m="p") %>% (function(x) 1 - x) %>% as.dist
set.seed(400)
encode_hclust = hclust(encode_enrichment_dist,method="mcquitty")
pdf("figures/temp.hclust2.pdf",height = 4, width = 30)
plot(encode_hclust)
dev.off()
# use clustering for 4 well defined clusters and manually annotated the least coherent cluster of small and noncoding RNAs
encode_class_data = encode_hclust %>% cutree(10) %>% as_tibble(rownames="id") %>% rename(cluster = value) %>% 
	arrange(cluster) %>% separate(id,c("rbp","cells"),":",remove=FALSE) %>% select(id,rbp,cluster) %>% 
	inner_join(tibble(class = c("YRNA", "tRNA/snRNA","MtRNA","snoRNA","5' UTR","Splice site","3' UTR","CDS","MtRNA","Intron"), cluster = seq(10))) %>% 
	mutate(
		class = replace(class, rbp %in% c("SLBP"), "3' UTR"),
	) %>% 
	mutate(class = factor(class, levels = c("5' UTR","CDS","3' UTR","Splice site","Intron","MtRNA","YRNA","snoRNA","tRNA/snRNA")))
# snoRNA/YRNA/7SK
set.seed(400)
encode_tsne = Rtsne::Rtsne(encode_enrichment_dist,perplexity = 20, is_distance = TRUE)
tsne_data = tibble(id = encode_enrichment_dist %>% as.matrix %>% row.names) %>% bind_cols(encode_tsne$Y %>% as_tibble %>% setNames(c("tsne_1","tsne_2"))) %>% separate(id,c("rbp","cells"),":", remove=FALSE) %>% inner_join(encode_class_data) %>% mutate(cells = ifelse(cells == "H","HepG2","K562"))

samba_colors = c("#1B85ED", "#1AA2F6", "#00BFFF", "#4AC596", "#00CC00", "#A7D400", "#FFD700", "#FFBE00", "#FFA500")

pdf("figures/encode3_eclip_tsne.reference.pdf",height = 1.4, width = 2.5)
ggplot(tsne_data, aes(tsne_1, tsne_2,color = class,label=rbp)) + theme_bw(base_size = 7) + 
	geom_point(size = 0.8,stroke=0)  + theme(panel.grid = element_blank(),aspect.ratio = 1,legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm")) + 
	xlab("t-SNE 1") + ylab("t-SNE 2") + scale_color_manual(values = c(samba_colors,"black")) #+ geom_text(size = 0.2,color='black') 
dev.off() 

write_tsv(encode_enrichment_data, "encode3_eclip_enrichment.reference.tsv")
write_tsv(encode_summary_data, "encode3_feature_summary.reference.tsv")
write_tsv(tsne_data, "encode3_class_assignment.reference.tsv")
