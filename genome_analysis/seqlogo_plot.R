library('ggplot2')
library('ggseqlogo')

setwd('E:/Projects/GenomeIntronStats')

data_5ss = read.csv('Genome/exons_introns_junction_seq_base_frequency_5ss.csv',row.names = 1)
data_5ss = t(data_5ss[1:10,])

ggseqlogo(data_5ss)+
  theme_bw()+
  scale_fill_manual(values = c('#70CDBE','#8FB4DC','#F5AA61','#EB7E60'))+
  scale_y_continuous(limit = c(0,1.5) ,breaks = seq(0, 1.5, 0.5))+
  theme(
    plot.title = element_blank(),
    strip.text.x = element_text( size = 45, color = '#2F4554'),
    axis.text.x =  element_blank(),
    axis.text.y = element_text(size =45),
    axis.title.x = element_text(size = 45),
    axis.title.y = element_text(size = 45),
    legend.title = element_blank(),
    legend.text = element_text(size = 35),
    legend.background = element_blank(),
    legend.key = element_rect(fill = NA, colour = NA, size=1),
    legend.position = 'none',
    legend.position.inside = c(0.15,0.2))

ggsave("seq_logo_human_5ss.pdf", device = "pdf", width = 16, height = 12, dpi = 300)



data_5ss = read.csv('Genome/exons_introns_junction_seq_base_frequency_3ss.csv',row.names = 1)
data_5ss = t(data_5ss[1:10,])

ggseqlogo(data_5ss)+
  theme_bw()+
  scale_fill_manual(values = c('#70CDBE','#8FB4DC','#F5AA61','#EB7E60'))+
  scale_y_continuous(limit = c(0,1.5) ,breaks = seq(0, 1.5, 0.5))+
  theme(
    plot.title = element_blank(),
    strip.text.x = element_text( size = 45, color = '#2F4554'),
    axis.text.x =  element_blank(),
    axis.text.y = element_text(size =45),
    axis.title.x = element_text(size = 45),
    axis.title.y = element_text(size = 45),
    legend.title = element_blank(),
    legend.text = element_text(size = 35),
    legend.background = element_blank(),
    legend.key = element_rect(fill = NA, colour = NA, size=1),
    legend.position = 'none',
    legend.position.inside = c(0.15,0.2))

ggsave("seq_logo_human_3ss.pdf", device = "pdf", width = 16, height = 12, dpi = 300)
