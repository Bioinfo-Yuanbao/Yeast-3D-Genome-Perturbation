summarize_domains<-function(dis_hic,hic_bin,chr_contact){
  all_ig<-vector()
  all_dis<-vector()
  all_cv<-vector()
  all_stren<-vector()
  hic_bin_stream<-hic_bin
  chr4_contact<-chr_contact
  glouble<-unique(hic_bin_stream$glouble[grep("glouble",hic_bin_stream$glouble)])
  for (j in glouble) {
    test_dat3<-hic_bin_stream[hic_bin_stream$glouble%in%j,]
    test_dat3$ratio[test_dat3$ratio%in%c(Inf)]<-1
    test_dat3$ratio[test_dat3$ratio%in%c(-Inf)]<- -1
    ig<-mean(c(max(test_dat3$ratio[test_dat3$ratio>0]),abs(min(test_dat3$ratio[test_dat3$ratio<0]))))
    all_ig<-c(all_ig,ig)
    dis_glouble<-dis_hic[as.character(test_dat3$name),as.character(test_dat3$name)]
    dis<-as.vector(dis_glouble[lower.tri (dis_glouble, diag = FALSE)])
    dis<-mean(dis[dis!=0])
    all_dis<-c(all_dis,dis)
    contact1<-as.data.frame(melt(chr4_contact[as.character(test_dat3$name),as.character(test_dat3$name)]))
    contact1<-contact1[!contact1$value==0,]
    contact1$a<-apply(contact1,1,function(x){max(x[1:2])});
    contact1$b<-apply(contact1,1,function(x){min(x[1:2])});
    contact1$ab<-paste(contact1$a,contact1$b,sep = "_")
    contact1<-contact1[!duplicated(contact1$ab),]
    contact1$len<-contact1$a-contact1$b
    stren<-mean(contact1$value)
    all_stren<-c(all_stren,stren)
    if(dim(contact1)[1]>1){
      contact_mean<-aggregate(contact1$value,by=list(contact1$len),FUN=mean)
      contact1$mean<-contact_mean$x[match(contact1$len,contact_mean$Group.1)]
      contact1$r<-contact1$value/contact1$mean
      cv<-sd(contact1$r)/mean(contact1$r)
      all_cv<-c(all_cv,cv)
    } else {
      cv<- 0
      all_cv<-c(all_cv,cv)
    }
  }
  mat1<-data.frame(glouble=glouble,ig=all_ig,dis=all_dis,cv=all_cv,stren=all_stren)
  return(mat1)
}
