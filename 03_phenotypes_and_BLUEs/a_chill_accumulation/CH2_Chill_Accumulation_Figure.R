suppressMessages({library(readxl); library(data.table); library(ggplot2)})
f <- commandArgs(TRUE)[1]
d <- as.data.frame(suppressMessages(read_excel(f, sheet=1, col_names=FALSE, skip=3)))
num <- function(x) suppressWarnings(as.numeric(x))
mk <- function(i0, nm, cols) { x <- data.table(time=d[[i0]], C=num(d[[i0+2]]), applied=num(d[[cols[1]]]), W=num(d[[cols[2]]]), YC=num(d[[cols[3]]]), R=num(d[[cols[4]]]), WK=num(d[[cols[5]]])); x <- x[!is.na(time)]; x[, yr := nm]; x }
Y1 <- mk(1, "Year 1 (winter 2024-25)", c(5,6,7,8,9)); Y2 <- mk(11, "Year 2 (winter 2025-26)", c(17,17,18,19,20))
# Year 2 sheet has no separate Weinberger column: count 0-7.2 C from the first -2.2 C
f0 <- Y2$time[which(Y2$C <= -2.2)[1]]; Y2[, W := cumsum(C >= 0 & C <= 7.2 & time >= f0)]
cat("Y1 rows", nrow(Y1), range(Y1$time), "\n"); cat("Y2 rows", nrow(Y2), range(Y2$time), "\n")
# verify chill hours at 8:00 AM of collection day: count hours with 0<=C<=7.2 from start
chk <- function(Y, start, coll) { s <- as.POSIXct(start, tz="UTC"); out <- sapply(coll, function(cd) { e <- as.POSIXct(cd, tz="UTC"); sum(Y$C[Y$time >= s & Y$time < e] >= 0 & Y$C[Y$time >= s & Y$time < e] <= 7.2, na.rm=TRUE) }); out }
cat("Y1 chill 1.1, 1.2:", chk(Y1, "2024-11-23 08:00", c("2024-12-06 08:00","2024-12-18 08:00")), "\n")
cat("Y2 chill 2.1, 2.2:", chk(Y2, "2025-11-10 08:00", c("2025-12-11 08:00","2026-01-05 08:00")), "\n")
cat("applied col at collections: "); for (cd in c("2024-12-06 08:00","2024-12-18 08:00")) cat(Y1$applied[which.min(abs(as.numeric(Y1$time - as.POSIXct(cd,tz="UTC"))))], " "); for (cd in c("2025-12-11 08:00","2026-01-05 08:00")) cat(Y2$applied[which.min(abs(as.numeric(Y2$time - as.POSIXct(cd,tz="UTC"))))], " "); cat("\n")
# first <= -2.2 C
cat("first <=-2.2:", format(Y1$time[which(Y1$C <= -2.2)[1]]), format(Y2$time[which(Y2$C <= -2.2)[1]]), "\n")
cat("Winter ends: Y1 last applied", tail(Y1$applied[is.finite(Y1$applied)],1), " Y2", tail(Y2$applied[is.finite(Y2$applied)],1), "\n")
# figure
colls <- data.table(yr=c(rep("Year 1 (winter 2024-25)",2), rep("Year 2 (winter 2025-26)",2)), exp=c("Exp. 1.1","Exp. 1.2","Exp. 2.1","Exp. 2.2"), time=as.POSIXct(c("2024-12-06 08:00","2024-12-18 08:00","2025-12-11 08:00","2026-01-05 08:00"), tz="UTC"), chill=c(154,226,264,416))
A <- rbind(Y1, Y2)
L <- melt(A[, .(time, yr, M0=applied, `Modified Weinberger`=W, `Yazzetti and Clark`=YC, `Modified Richardson`=R, `Warmund and Krumme`=WK)], id.vars=c("time","yr"), variable.name="model", value.name="cum")
lab0 <- "0 to 7.2 \u00B0C (as applied)"; L[, model := factor(ifelse(model=="M0", lab0, as.character(model)), levels=c(lab0,"Modified Weinberger","Yazzetti and Clark","Modified Richardson","Warmund and Krumme"))]
L <- L[is.finite(cum) & time <= as.POSIXct("2025-03-15", tz="UTC") | (is.finite(cum) & time >= as.POSIXct("2025-11-01", tz="UTC") & time <= as.POSIXct("2026-03-15", tz="UTC"))]
cols <- c("#000000", "#0072B2", "#009E73", "#D55E00", "#CC79A7"); names(cols) <- c(lab0,"Modified Weinberger","Yazzetti and Clark","Modified Richardson","Warmund and Krumme")
p <- ggplot(L, aes(time, cum, colour=model, linewidth=model)) + geom_line() +
  scale_linewidth_manual(values=setNames(c(1.1,0.5,0.5,0.5,0.5), names(cols)), guide="none") +
  scale_colour_manual(values=cols, name=NULL) +
  geom_vline(data=colls, aes(xintercept=time), linetype="dashed", colour="grey40", linewidth=0.3) +
  geom_point(data=colls, aes(time, chill), inherit.aes=FALSE, shape=21, size=2.6, fill="white", colour="black", stroke=0.8) +
  geom_text(data=colls, aes(time, Inf, label=paste0(exp, " (", chill, " h)")), inherit.aes=FALSE, angle=90, hjust=1.05, vjust=-0.4, size=2.8) +
  facet_wrap(~yr, scales="free_x", ncol=2) + scale_x_datetime(date_labels="%b", date_breaks="1 month") +
  guides(colour=guide_legend(nrow=2)) + labs(x=NULL, y="Cumulative chill (h or chill units)") + theme_bw(base_size=10) + theme(legend.position="bottom", panel.grid.minor=element_blank(), strip.background=element_rect(fill="grey92"), legend.key.width=unit(1.2,"cm"))
ggsave("Fig_S_Chill_accumulation.png", p, width=8.5, height=3.9, dpi=300)
cat("saved\n")
