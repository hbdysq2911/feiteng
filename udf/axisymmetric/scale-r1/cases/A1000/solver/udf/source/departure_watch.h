/* Read-only detachment measurements from the accepted, replicated VOF field.
 * Include after the model internals. Register the callbacks in model.c. */
#ifndef PM_DEPARTURE_WATCH_H
#define PM_DEPARTURE_WATCH_H

#if !RP_HOST
typedef struct {
    int cells;
    int pit;
    int wall;
    int platform;
    double volume;
    double outside_volume;
    double outside_x_moment;
} PMDepartureBody;

static unsigned char departure_seen[PM_MAX_CELLS];
static unsigned char departure_walls[PM_MAX_CELLS];
static int departure_queue[PM_MAX_CELLS];

static PMDepartureBody departure_largest_outside(double threshold)
{
    PMDepartureBody largest = {0};
    int first;

    memset(departure_seen, 0, (size_t)pm_nc * sizeof(departure_seen[0]));
    for (first = 0; first < pm_nc; ++first) {
        PMDepartureBody body = {0};
        int head = 0, tail = 0;

        if (departure_seen[first] || pm_cells[first].av < threshold)
            continue;
        departure_seen[first] = 1;
        departure_queue[tail++] = first;

        while (head < tail) {
            const int cell = departure_queue[head++];
            const PMCell *owner = &pm_cells[cell];
            const double vapor_volume = owner->av * owner->V;
            int edge;

            ++body.cells;
            body.volume += vapor_volume;
            if (pm_seed_cell(owner->zone)) {
                body.pit = 1;
            } else {
                body.outside_volume += vapor_volume;
                body.outside_x_moment += vapor_volume * owner->x;
            }
            if (departure_walls[cell]) {
                body.wall = 1;
                if (departure_walls[cell] & 2)
                    body.platform = 1;
            }

            for (edge = 0; edge < owner->nn; ++edge) {
                const int next = pm_neighbors[owner->off + edge];
                if (!departure_seen[next] && pm_cells[next].av >= threshold) {
                    departure_seen[next] = 1;
                    departure_queue[tail++] = next;
                }
            }
        }

        /* Rank the components by resolved vapor outside the pit. This lets a
         * pit remnant coexist with a larger main bubble after separation. */
        if (body.outside_volume > largest.outside_volume ||
            (body.outside_volume == largest.outside_volume && body.volume > largest.volume))
            largest = body;
    }

    return largest;
}

static double departure_x_m(const PMDepartureBody *body)
{
    return body->outside_volume > 0.0 ? body->outside_x_moment / body->outside_volume : 0.0;
}

static double departure_diameter_mm(const PMDepartureBody *body)
{
    const double volume = body->volume * PM_INTEGRAL_FACTOR;
    return 1.0e3 * cbrt(6.0 * volume / PM_PI);
}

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

static void departure_watch_emit(void)
{
    const double time = (double)CURRENT_TIME;
    const long long step = (long long)N_TIME;
    const double dt = (double)CURRENT_TIMESTEP;
    PMDepartureBody body50, body10, body01;
    int valid, attached, face;

    if (pm_rank() != 0)
        return;
    if (!pm_ready || pm_fault || pm_committed_step != N_TIME || pm_nc <= 0 ||
        pm_nc > PM_MAX_CELLS || !pm_cells || !pm_neighbors || !pm_faces ||
        !pm_clock_equal(time, pm_last_commit, dt)) {
        Message("[DEPARTURE] step=%lld time=%.17g valid=0 attached=1 reason=no_accepted_model_state\n", step, time);
        return;
    }

    /* All ranks have the current accepted owner fields after the commit.
     * Only rank zero traverses them. No extra owner exchange is needed. */
    scale_observe(step,time);
    memset(departure_walls, 0, (size_t)pm_nc * sizeof(departure_walls[0]));
    for (face = 0; face < pm_nf; ++face) {
        const PMFace *wall = &pm_faces[face];
        const unsigned char tag = wall->wall == 40 ? 3u : 1u;
        departure_walls[wall->ci] |= tag;
    }
    body50 = departure_largest_outside(0.50);
    body10 = departure_largest_outside(0.10);
    body01 = departure_largest_outside(0.01);

    valid = body50.outside_volume > 0.0 && body10.outside_volume > 0.0 && body01.outside_volume > 0.0;
    attached = !valid || body50.pit || body50.wall || body10.pit || body10.wall || body01.pit || body01.wall;
    Message("[DEPARTURE] step=%lld time=%.17g valid=%d attached=%d "
            "pit50=%d wall50=%d platform50=%d volume50_m3=%.17g outside50_m3=%.17g diameter50_mm=%.17g x50_m=%.17g cells50=%d "
            "pit10=%d wall10=%d platform10=%d volume10_m3=%.17g outside10_m3=%.17g diameter10_mm=%.17g x10_m=%.17g cells10=%d "
            "pit01=%d wall01=%d platform01=%d volume01_m3=%.17g outside01_m3=%.17g diameter01_mm=%.17g x01_m=%.17g cells01=%d\n",
            step, time, valid, attached,
            body50.pit, body50.wall, body50.platform, body50.volume * PM_INTEGRAL_FACTOR,
            body50.outside_volume * PM_INTEGRAL_FACTOR, departure_diameter_mm(&body50), departure_x_m(&body50), body50.cells,
            body10.pit, body10.wall, body10.platform, body10.volume * PM_INTEGRAL_FACTOR,
            body10.outside_volume * PM_INTEGRAL_FACTOR, departure_diameter_mm(&body10), departure_x_m(&body10), body10.cells,
            body01.pit, body01.wall, body01.platform, body01.volume * PM_INTEGRAL_FACTOR,
            body01.outside_volume * PM_INTEGRAL_FACTOR, departure_diameter_mm(&body01), departure_x_m(&body01), body01.cells);
}
#endif
#endif
