/* Include inside the compute-side section of departure_watch.h.
 * Called on compute node 0 only, on the accepted replicated mesh. */
static void scale_observe(long long step, double now)
{
    int i, good;
    double vpit = 0., capacity = 0., outside = 0., qfilm = 0.;
    FILE *stream;
    double head[5];
    for (i=0; i<pm_nc; ++i) {
        const PMCell *c = &pm_cells[i];
        if (!c->fluid) continue;
        if (pm_seed_cell(c->zone)) {
            capacity += c->V;
            vpit += c->V * c->av;
        } else {
            outside += c->V * c->av;
        }
    }
    head[0]=6202701.; head[1]=(double)step; head[2]=now;
    head[3]=(double)pm_nf; head[4]=10.;
    stream = fopen("reports/scale_latest.bin", "wb");
    if (!stream) {
        Message("[SCALE_IO_ERROR] open failed step=%lld\n",step);
        return;
    }
    good = (fwrite(head,sizeof(double),5,stream)==5);
    for (i=0;good && i<pm_nf;++i) {
        const PMFace *w=&pm_faces[i];
        double row[10];
        row[0]=(double)w->wall; row[1]=w->x; row[2]=w->y;
        row[3]=w->A*PM_INTEGRAL_FACTOR;
        row[4]=w->hist[PF_TW]; row[5]=w->hist[PF_DELTA]; row[6]=w->hist[PF_Q];
        row[7]=w->hist[PF_STATE]; row[8]=w->hist[PF_TIME];
        row[9]=pm_cells[w->ci].av;
        qfilm+=row[3]*row[6];
        good=(fwrite(row,sizeof(double),10,stream)==10);
    }
    if (fclose(stream)!=0 || !good) {
        Message("[SCALE_IO_ERROR] write failed step=%lld\n",step);
        return;
    }
    Message("[SCALE] step=%lld t=%.17g ranks=%d pit_m3=%.17g capacity_m3=%.17g pool_m3=%.17g Qfilm_W=%.17g walls=%d\n",
            step,now,pm_ranks(),vpit*PM_INTEGRAL_FACTOR,capacity*PM_INTEGRAL_FACTOR,
            outside*PM_INTEGRAL_FACTOR,qfilm,pm_nf);
}
