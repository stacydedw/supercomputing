#include <mpi.h>
#include <omp.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPE
#include <mpe.h>
#define PROF_INIT() MPE_Init_log()
#define PROF_STATE(b, e, name, color) MPE_Describe_state(b, e, name, color)
#define PROF_EVENT_ID() MPE_Log_get_event_number()
#define PROF_EVENT(id) MPE_Log_event(id, 0, (char *)0)
#define PROF_FINISH(file) MPE_Finish_log(file)
#else
#define PROF_INIT()
#define PROF_STATE(b, e, name, color) ((void)(b), (void)(e))
#define PROF_EVENT_ID() 0
#define PROF_EVENT(id) ((void)(id))
#define PROF_FINISH(file)
#endif

typedef struct {
    int nx, ny, nz;
    int lx, ly;
    int sx, sy;
    double cx, cy, cz, inv_den, a;
    double *x2, *y2, *z2;
    size_t stride_i, stride_j;
} Grid;

typedef struct {
    MPI_Comm cart;
    int left, right, down, up;
    MPI_Datatype ytype;
    MPI_Request req[8];
} Halo;

typedef struct {
    int nx, ny, nz;
    int px, py;
    double eps, a;
    int maxit;
    int overlap;
    int nonblocking_norm;
} Params;

static void die(const char *msg) //при ошибке в одном процессе завершает все
{
    fprintf(stderr, "ERROR: %s\n", msg);
    MPI_Abort(MPI_COMM_WORLD, 1);
}

static void parse_args(int argc, char **argv, Params *p) //парсим (разделяем аргументы вида n=560 px=2 py=2)
{
    p->nx = p->ny = p->nz = 128;
    p->px = p->py = 0;
    p->eps = 1e-8;
    p->a = 1e5;
    p->maxit = 1000000;
    p->overlap = 1;
    p->nonblocking_norm = 1;
    for (int i = 1; i < argc; i++) {
        char *eq = strchr(argv[i], '=');
        if (!eq) die("arguments must look like key=value");
        *eq = '\0';
        const char *key = argv[i];
        const char *val = eq + 1;
        if (!strcmp(key, "n")) p->nx = p->ny = p->nz = atoi(val);
        else if (!strcmp(key, "nx")) p->nx = atoi(val);
        else if (!strcmp(key, "ny")) p->ny = atoi(val);
        else if (!strcmp(key, "nz")) p->nz = atoi(val);
        else if (!strcmp(key, "px")) p->px = atoi(val);
        else if (!strcmp(key, "py")) p->py = atoi(val);
        else if (!strcmp(key, "eps")) p->eps = atof(val);
        else if (!strcmp(key, "a")) p->a = atof(val);
        else if (!strcmp(key, "maxit")) p->maxit = atoi(val);
        else if (!strcmp(key, "overlap")) p->overlap = atoi(val);
        else if (!strcmp(key, "nbnorm")) p->nonblocking_norm = atoi(val);
        else die("unknown argument");
    }
    if (p->nx < 3 || p->ny < 3 || p->nz < 3) die("grid must be at least 3 nodes per axis");
}

static inline size_t at(const Grid *g, int i, int j, int k) //трехмерный массив в одномерный 
{
    return (size_t)i * g->stride_i + (size_t)j * g->stride_j + (size_t)k;
}

static void split_innerpart(int innerpart, int parts, int coord, int *count, int *start) 
{
    int base = innerpart / parts; 
    int rem = innerpart % parts;
    *count = base + (coord < rem ? 1 : 0); //число локальных узлов процесса c, скобка Айверсона (1 если истинно, о иначе)
    *start = coord * base + (coord < rem ? coord : rem); //смещение начала блока процесса, глобальный индекс первого внутр. узла, который достался процессу
}

static void init_grid(Grid *g, const Params *p, const int *coords, const int *dims)
{
    g->nx = p->nx;
    g->ny = p->ny;
    g->nz = p->nz;
    if (p->nx - 2 < dims[0] || p->ny - 2 < dims[1]) die("too many processes for this grid");
    split_innerpart(p->nx - 2, dims[0], coords[0], &g->lx, &g->sx);
    split_innerpart(p->ny - 2, dims[1], coords[1], &g->ly, &g->sy);
    double hx = 2.0 / (p->nx - 1); // шаг по X Dx / (Nx-1)
    double hy = 2.0 / (p->ny - 1);
    double hz = 2.0 / (p->nz - 1);
    g->cx = 1.0 / (hx * hx);
    g->cy = 1.0 / (hy * hy);
    g->cz = 1.0 / (hz * hz);
    g->a = p->a;
    g->inv_den = 1.0 / (2.0 * g->cx + 2.0 * g->cy + 2.0 * g->cz + p->a);
    g->stride_j = (size_t)p->nz;
    g->stride_i = (size_t)(g->ly + 2) * g->stride_j;
    g->x2 = malloc(sizeof(double) * (g->lx + 2));
    g->y2 = malloc(sizeof(double) * (g->ly + 2));
    g->z2 = malloc(sizeof(double) * p->nz);
    for (int i = 0; i < g->lx + 2; i++) {
        double x = -1.0 + (g->sx + i) * hx;
        g->x2[i] = x * x;
    }
    for (int j = 0; j < g->ly + 2; j++) {
        double y = -1.0 + (g->sy + j) * hy;
        g->y2[j] = y * y;
    }
    for (int k = 0; k < p->nz; k++) {
        double z = -1.0 + k * hz;
        g->z2[k] = z * z;
    }
}

static double *alloc_field(const Grid *g)
{
    size_t bytes = (size_t)(g->lx + 2) * g->stride_i * sizeof(double);
    size_t rounded = (bytes + 63) / 64 * 64;
    double *f = aligned_alloc(64, rounded);
    if (!f) die("out of memory");
    return f;
}

static void fill_field(double *f, const Grid *g)
{
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < g->lx + 2; i++) {
        for (int j = 0; j < g->ly + 2; j++) {
            int gi = g->sx + i;
            int gj = g->sy + j;
            int edge_xy = (gi == 0 || gi == g->nx - 1 || gj == 0 || gj == g->ny - 1);
            for (int k = 0; k < g->nz; k++) {
                int edge = edge_xy || k == 0 || k == g->nz - 1;
                f[at(g, i, j, k)] = edge ? g->x2[i] + g->y2[j] + g->z2[k] : 0.0;
            }
        }
    }
}

static double compute_block(const double *restrict old, double *restrict nw, const Grid *g,
                            int i0, int i1, int j0, int j1)
{
    double maxd = 0.0;
    const size_t si = g->stride_i;
    const size_t sj = g->stride_j;
    const int nz = g->nz;
    const double cx = g->cx, cy = g->cy, cz = g->cz, inv = g->inv_den, a = g->a;
    #pragma omp parallel for collapse(2) schedule(static) reduction(max : maxd)
    for (int i = i0; i <= i1; i++) {
        for (int j = j0; j <= j1; j++) {
            const size_t base = (size_t)i * si + (size_t)j * sj;
            const double *c = old + base;
            const double *xm = c - si, *xp = c + si, *ym = c - sj, *yp = c + sj;
            double *out = nw + base;
            const double xy2 = g->x2[i] + g->y2[j];
            double m = 0.0;
            #pragma omp simd reduction(max : m)
            for (int k = 1; k < nz - 1; k++) {
                double rho = 6.0 - a * (xy2 + g->z2[k]);
                double v = ((xp[k] + xm[k]) * cx + (yp[k] + ym[k]) * cy +
                            (c[k + 1] + c[k - 1]) * cz - rho) * inv;
                double d = fabs(v - c[k]);
                out[k] = v;
                m = d > m ? d : m;
            }
            maxd = m > maxd ? m : maxd;
        }
    }
    return maxd;
}

static double compute_border(const double *old, double *nw, const Grid *g) //только 4 граничных слоя
{
    double d = 0.0, t;
    int lx = g->lx, ly = g->ly;
    t = compute_block(old, nw, g, 1, 1, 1, ly); // левая грань i=1
    d = t > d ? t : d;
    if (lx > 1) { // правая i=lx
        t = compute_block(old, nw, g, lx, lx, 1, ly); 
        d = t > d ? t : d;
    }
    if (lx > 2) { // нижняя j=1
        t = compute_block(old, nw, g, 2, lx - 1, 1, 1);
        d = t > d ? t : d;
        if (ly > 1) { // верхняя j=ly
            t = compute_block(old, nw, g, 2, lx - 1, ly, ly);
            d = t > d ? t : d;
        }
    }
    return d;
}

static double compute_inner(const double *old, double *nw, const Grid *g) //внутр узлы
{
    if (g->lx > 2 && g->ly > 2) return compute_block(old, nw, g, 2, g->lx - 1, 2, g->ly - 1);
    return 0.0;
}

static void halo_setup(Halo *h, const Grid *g, MPI_Comm cart)
{
    h->cart = cart;
    MPI_Cart_shift(cart, 0, 1, &h->left, &h->right); //возвращает ранги соседей по x
    MPI_Cart_shift(cart, 1, 1, &h->down, &h->up);
    MPI_Type_vector(g->lx, g->nz, (int)g->stride_i, MPI_DOUBLE, &h->ytype);
    MPI_Type_commit(&h->ytype);
}

static void halo_start(Halo *h, double *f, const Grid *g) //8 неблокирующих операций передачи гало слоев 
{
    int xcount = g->ly * g->nz;
    MPI_Isend(f + at(g, 1, 1, 0), xcount, MPI_DOUBLE, h->left, 0, h->cart, &h->req[0]);
    MPI_Irecv(f + at(g, 0, 1, 0), xcount, MPI_DOUBLE, h->left, 1, h->cart, &h->req[1]);
    MPI_Isend(f + at(g, g->lx, 1, 0), xcount, MPI_DOUBLE, h->right, 1, h->cart, &h->req[2]);
    MPI_Irecv(f + at(g, g->lx + 1, 1, 0), xcount, MPI_DOUBLE, h->right, 0, h->cart, &h->req[3]);
    MPI_Isend(f + at(g, 1, 1, 0), 1, h->ytype, h->down, 2, h->cart, &h->req[4]);
    MPI_Irecv(f + at(g, 1, 0, 0), 1, h->ytype, h->down, 3, h->cart, &h->req[5]);
    MPI_Isend(f + at(g, 1, g->ly, 0), 1, h->ytype, h->up, 3, h->cart, &h->req[6]);
    MPI_Irecv(f + at(g, 1, g->ly + 1, 0), 1, h->ytype, h->up, 2, h->cart, &h->req[7]);
}

static void halo_finish(Halo *h) //ждем окончания всех операций
{
    MPI_Waitall(8, h->req, MPI_STATUSES_IGNORE);
}

int main(int argc, char **argv)
{
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int wrank, wsize;
    MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
    MPI_Comm_size(MPI_COMM_WORLD, &wsize);
    PROF_INIT();
    int ev_border_b = PROF_EVENT_ID(), ev_border_e = PROF_EVENT_ID();
    int ev_post_b = PROF_EVENT_ID(), ev_post_e = PROF_EVENT_ID();
    int ev_inner_b = PROF_EVENT_ID(), ev_inner_e = PROF_EVENT_ID();
    int ev_wait_b = PROF_EVENT_ID(), ev_wait_e = PROF_EVENT_ID();
    int ev_norm_b = PROF_EVENT_ID(), ev_norm_e = PROF_EVENT_ID();
    PROF_STATE(ev_border_b, ev_border_e, "border compute", "red");
    PROF_STATE(ev_post_b, ev_post_e, "post Isend/Irecv", "yellow");
    PROF_STATE(ev_inner_b, ev_inner_e, "inner compute", "green");
    PROF_STATE(ev_wait_b, ev_wait_e, "Waitall halo", "blue");
    PROF_STATE(ev_norm_b, ev_norm_e, "norm reduce", "purple");

    if (provided < MPI_THREAD_FUNNELED && wrank == 0)
        fprintf(stderr, "WARNING: MPI_THREAD_FUNNELED is not provided\n");

    Params p;
    parse_args(argc, argv, &p);

    int dims[2] = {p.px, p.py};
    MPI_Dims_create(wsize, 2, dims); // если px=py=0 — MPI сам подберёт квадратную решётку
    int periods[2] = {0, 0};
    MPI_Comm cart;
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, 1, &cart); //reorder=1 разрешает MPI перенумеровать процессы так, чтобы логические соседи оказались физически ближе
    int crank, coords[2];
    MPI_Comm_rank(cart, &crank);
    MPI_Cart_coords(cart, crank, 2, coords);

    Grid g;
    init_grid(&g, &p, coords, dims);
    Halo h;
    halo_setup(&h, &g, cart);

    double *old = alloc_field(&g);
    double *nw = alloc_field(&g);
    fill_field(old, &g);
    fill_field(nw, &g);

    double t_border = 0, t_post = 0, t_inner = 0, t_wait = 0, t_norm = 0; 
    double norm_send = 0.0, norm_recv = 1e300;
    MPI_Request norm_req = MPI_REQUEST_NULL;
    int pending = 0, converged = 0, iter = 0;

    MPI_Barrier(cart);
    double t_start = MPI_Wtime();

    while (iter < p.maxit) {
        iter++;
        double t0 = MPI_Wtime();
        PROF_EVENT(ev_border_b);
        double d_border = compute_border(old, nw, &g); // этап 1: граничные слои
        PROF_EVENT(ev_border_e);
        double t1 = MPI_Wtime();
        PROF_EVENT(ev_post_b);
        halo_start(&h, nw, &g); // этап 2: запуск Isend/Irecv
        PROF_EVENT(ev_post_e);
        double t2 = MPI_Wtime();
        double t3 = t2;
        if (!p.overlap) {
            PROF_EVENT(ev_wait_b);
            halo_finish(&h);
            PROF_EVENT(ev_wait_e);
            t3 = MPI_Wtime();
            t_wait += t3 - t2;
        }
        PROF_EVENT(ev_inner_b);
        double d_inner = compute_inner(old, nw, &g); // этап 3: внутренние узлы
        PROF_EVENT(ev_inner_e);
        double t4 = MPI_Wtime();
        if (p.overlap) {
            PROF_EVENT(ev_wait_b);
            halo_finish(&h);
            PROF_EVENT(ev_wait_e);
        }
        double t5 = MPI_Wtime();
        if (p.overlap) t_wait += t5 - t4;
        t_border += t1 - t0;
        t_post += t2 - t1;
        t_inner += t4 - t3;

        double local = d_border > d_inner ? d_border : d_inner;
        double *tmp = old;
        old = nw;
        nw = tmp;

        double t6 = MPI_Wtime();
        PROF_EVENT(ev_norm_b);
        if (p.nonblocking_norm) {
            if (pending) {
                MPI_Wait(&norm_req, MPI_STATUS_IGNORE);
                pending = 0;
                if (norm_recv < p.eps) converged = 1;
            }
            if (!converged) {
                norm_send = local;
                MPI_Iallreduce(&norm_send, &norm_recv, 1, MPI_DOUBLE, MPI_MAX, cart, &norm_req);
                pending = 1;
            }
        } else {
            MPI_Allreduce(&local, &norm_recv, 1, MPI_DOUBLE, MPI_MAX, cart);
            if (norm_recv < p.eps) converged = 1;
        }
        PROF_EVENT(ev_norm_e);
        t_norm += MPI_Wtime() - t6;
        if (converged) break;
    }
    if (pending) {
        MPI_Wait(&norm_req, MPI_STATUS_IGNORE);
        pending = 0;
    }

    MPI_Barrier(cart);
    double elapsed = MPI_Wtime() - t_start;

    double err = 0.0, sum = 0.0;
    for (int i = 1; i <= g.lx; i++)
        for (int j = 1; j <= g.ly; j++)
            for (int k = 1; k < g.nz - 1; k++) {
                double v = old[at(&g, i, j, k)];
                double e = fabs(v - (g.x2[i] + g.y2[j] + g.z2[k]));
                err = e > err ? e : err;
                sum += v;
            }

    double loc[5] = {elapsed, t_border, t_post, t_inner, t_wait};
    double mx[5];
    MPI_Reduce(loc, mx, 5, MPI_DOUBLE, MPI_MAX, 0, cart);
    double tn_max;
    MPI_Reduce(&t_norm, &tn_max, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    double gerr, gsum;
    MPI_Reduce(&err, &gerr, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    MPI_Reduce(&sum, &gsum, 1, MPI_DOUBLE, MPI_SUM, 0, cart);

    if (crank == 0) {
        printf("RESULT nx=%d ny=%d nz=%d procs=%d px=%d py=%d threads=%d overlap=%d nbnorm=%d "
               "iters=%d time=%.6f err=%.6e lastdiff=%.6e sum=%.10e "
               "t_border=%.4f t_post=%.4f t_inner=%.4f t_wait=%.4f t_norm=%.4f\n",
               p.nx, p.ny, p.nz, wsize, dims[0], dims[1], omp_get_max_threads(), p.overlap,
               p.nonblocking_norm, iter, mx[0], gerr, norm_recv, gsum, mx[1], mx[2], mx[3], mx[4],
               tn_max);
        fflush(stdout);
    }

    PROF_FINISH("poisson.clog2");
    MPI_Type_free(&h.ytype);
    free(old);
    free(nw);
    free(g.x2);
    free(g.y2);
    free(g.z2);
    MPI_Comm_free(&cart);
    MPI_Finalize();
    return 0;
}