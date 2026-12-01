// Kinematic input shapers to minimize motion vibrations in XY plane
//
// Copyright (C) 2019-2020  Kevin O'Connor <kevin@koconnor.net>
// Copyright (C) 2020-2025  Dmitry Butyugin <dmbutyugin@google.com>
//
// Position-dependent shaper map (input_shaper_set_shaper_map):
// Copyright (C) 2026  Derek Wilson, Ilia
//
// This file may be distributed under the terms of the GNU GPLv3 license.

#include <math.h> // sqrt, exp
#include <stddef.h> // offsetof
#include <stdlib.h> // malloc
#include <string.h> // memset
#include "compiler.h" // __visible
#include "itersolve.h" // struct stepper_kinematics
#include "trapq.h" // struct move


/****************************************************************
 * Shaper initialization
 ****************************************************************/

static const int KIN_FLAGS[3] = { AF_X, AF_Y, AF_Z };

struct shaper_pulses {
    int num_pulses, p_ind;
    struct {
        double t, a;
    } pulses[10];
};

// Shift pulses around 'mid-point' t=0 so that the input shaper is an identity
// transformation for constant-speed motion (i.e. input_shaper(v * T) = v * T)
static void
shift_pulses(struct shaper_pulses *sp)
{
    int i;
    double ts = 0.;
    for (i = 0; i < sp->num_pulses; ++i)
        ts += sp->pulses[i].a * sp->pulses[i].t;
    for (i = 0; i < sp->num_pulses; ++i)
        sp->pulses[i].t -= ts;
    // Find the first pulse with positive time
    for (i = 0; i < sp->num_pulses; ++i)
        if (sp->pulses[i].t > 0) break;
    sp->p_ind = i;
}

static int
init_shaper(int n, double a[], double t[], struct shaper_pulses *sp)
{
    if (n < 0 || n > ARRAY_SIZE(sp->pulses)) {
        sp->num_pulses = 0;
        return -1;
    }
    int i;
    // Check that pulses go in pulse time increasing order
    for (i = 1; i < n; ++i)
        if (t[i-1] >= t[i])
            return -1;
    double sum_a = 0.;
    for (i = 0; i < n; ++i)
        sum_a += a[i];
    double inv_a = 1. / sum_a;
    // Reverse pulses vs their traditional definition
    for (i = 0; i < n; ++i) {
        sp->pulses[n-i-1].a = a[i] * inv_a;
        sp->pulses[n-i-1].t = -t[i];
    }
    sp->num_pulses = n;
    shift_pulses(sp);
    return 0;
}


/****************************************************************
 * Generic position calculation via shaper convolution
 ****************************************************************/

static inline double
get_axis_position(struct move *m, int axis, double move_time)
{
    double axis_r = m->axes_r.axis[axis - 'x'];
    double start_pos = m->start_pos.axis[axis - 'x'];
    double move_dist = move_get_distance(m, move_time);
    return start_pos + axis_r * move_dist;
}

// Calculate the position from the convolution of the shaper with input signal
static inline double
calc_position(struct move *m, int axis, double move_time
              , struct shaper_pulses *sp)
{
    double res = 0.;
    int num_pulses = sp->num_pulses, i;
    struct move *prev = m;
    double t = move_time;
    for (i = sp->p_ind - 1; i >= 0; --i) {
        t += sp->pulses[i].t;
        while (likely(t < 0.)) {
            prev = list_prev_entry(prev, node);
            t += prev->move_t;
        }
        res += sp->pulses[i].a * get_axis_position(prev, axis, t);
        t -= sp->pulses[i].t;
    }
    t = move_time;
    for (i = sp->p_ind; i < num_pulses; ++i) {
        t += sp->pulses[i].t;
        while (likely(t > m->move_t)) {
            t -= m->move_t;
            m = list_next_entry(m, node);
        }
        res += sp->pulses[i].a * get_axis_position(m, axis, t);
        t -= sp->pulses[i].t;
    }
    return res;
}


/****************************************************************
 * Position-dependent shaper map
 ****************************************************************/

// A grid of shapers, one per measured bed position. At each instant the
// shaped position is a weighted blend of the (up to) 4 shapers around the
// head's nominal XY position. The weights add up to 1 and every node shaper
// is centred (shift_pulses), so the blend is still an identity for
// constant-speed motion, and because the weights change continuously with
// position the shaped position never jumps. No flush is needed.

#define SHAPER_MAP_MAX_NODES 256

struct shaper_map {
    int nx, ny;                  // nodes along X and Y
    double x0, y0;               // position of node (0, 0)
    double inv_dx, inv_dy;       // 1 / node spacing (0 if only one node)
    double band_x, band_y;       // zone blend band as a fraction of a cell;
                                 //   0 = continuous bilinear blending
    double pre_active, post_active; // widest pulse window over all nodes
    struct shaper_pulses *nodes; // nx*ny shapers, index iy*nx + ix
};

static void
shaper_map_free(struct shaper_map *map)
{
    if (!map)
        return;
    free(map->nodes);
    free(map);
}

// Smooth 0->1 step across a band centred on the middle of the cell, so the
// node closest to the head is used alone outside the band
static inline double
zone_ramp(double f, double band)
{
    double lo = 0.5 - 0.5 * band;
    if (f <= lo)
        return 0.;
    if (f >= lo + band)
        return 1.;
    double s = (f - lo) / band;
    return s * s * (3. - 2. * s);
}

// Cell index and the two weights along one axis. Outside the grid the
// edge node is used on its own (no extrapolation).
static inline void
shaper_map_axis_weights(double p, double p0, double inv_d, int n, double band
                        , int *i0, double w[2])
{
    double u = (p - p0) * inv_d;
    if (n < 2 || u <= 0.) {
        *i0 = 0;
        w[0] = 1.;
        w[1] = 0.;
        return;
    }
    if (u >= n - 1) {
        *i0 = n - 2;
        w[0] = 0.;
        w[1] = 1.;
        return;
    }
    int i = (int)u;
    if (i > n - 2)
        i = n - 2;
    double f = u - i;
    if (band > 0.)
        f = zone_ramp(f, band);
    *i0 = i;
    w[0] = 1. - f;
    w[1] = f;
}

// Shaped position on one axis, blending the node shapers around the
// nominal (unshaped) XY position at move_time
static double
calc_position_mapped(struct move *m, int axis, double move_time
                     , struct shaper_map *map)
{
    struct coord c = move_get_coord(m, move_time);
    int ix, iy;
    double wx[2], wy[2];
    shaper_map_axis_weights(c.x, map->x0, map->inv_dx, map->nx, map->band_x
                            , &ix, wx);
    shaper_map_axis_weights(c.y, map->y0, map->inv_dy, map->ny, map->band_y
                            , &iy, wy);
    double res = 0.;
    int i, j;
    for (j = 0; j < 2; ++j) {
        if (wy[j] == 0.)
            continue;
        for (i = 0; i < 2; ++i) {
            double w = wx[i] * wy[j];
            if (w == 0.)
                continue;
            struct shaper_pulses *sp =
                &map->nodes[(iy + j) * map->nx + ix + i];
            res += w * calc_position(m, axis, move_time, sp);
        }
    }
    return res;
}


/****************************************************************
 * Kinematics-related shaper code
 ****************************************************************/

#define DUMMY_T 500.0

struct input_shaper {
    struct stepper_kinematics sk;
    struct stepper_kinematics *orig_sk;
    struct move m;
    struct shaper_pulses sp[3];
    // Optional per-axis position maps (X and Y only). A map is used only
    // while the regular shaper for that axis is enabled (sp[i].num_pulses
    // > 0), so disabling input shaping also disables the map.
    struct shaper_map *map[3];
};

// Shaped position on one axis: the map if one is loaded, else the regular
// single shaper
static inline double
shaper_axis_position(struct input_shaper *is, struct move *m, int axis
                     , double move_time)
{
    int ind = axis - 'x';
    struct shaper_map *map = is->map[ind];
    if (map)
        return calc_position_mapped(m, axis, move_time, map);
    return calc_position(m, axis, move_time, &is->sp[ind]);
}

// Optimized calc_position when only x axis is needed
static double
shaper_x_calc_position(struct stepper_kinematics *sk, struct move *m
                       , double move_time)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    struct shaper_pulses *sx = &is->sp[0];
    if (!sx->num_pulses)
        return is->orig_sk->calc_position_cb(is->orig_sk, m, move_time);
    is->m.start_pos.x = shaper_axis_position(is, m, 'x', move_time);
    return is->orig_sk->calc_position_cb(is->orig_sk, &is->m, DUMMY_T);
}

// Optimized calc_position when only y axis is needed
static double
shaper_y_calc_position(struct stepper_kinematics *sk, struct move *m
                       , double move_time)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    struct shaper_pulses *sy = &is->sp[1];
    if (!sy->num_pulses)
        return is->orig_sk->calc_position_cb(is->orig_sk, m, move_time);
    is->m.start_pos.y = shaper_axis_position(is, m, 'y', move_time);
    return is->orig_sk->calc_position_cb(is->orig_sk, &is->m, DUMMY_T);
}

// Optimized calc_position when only z axis is needed
static double
shaper_z_calc_position(struct stepper_kinematics *sk, struct move *m
                       , double move_time)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    struct shaper_pulses *sz = &is->sp[2];
    if (!sz->num_pulses)
        return is->orig_sk->calc_position_cb(is->orig_sk, m, move_time);
    is->m.start_pos.z = shaper_axis_position(is, m, 'z', move_time);
    return is->orig_sk->calc_position_cb(is->orig_sk, &is->m, DUMMY_T);
}

// General calc_position for all x, y, and z axes
static double
shaper_xyz_calc_position(struct stepper_kinematics *sk, struct move *m
                         , double move_time)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    if (!is->sp[0].num_pulses && !is->sp[1].num_pulses && !is->sp[2].num_pulses)
        return is->orig_sk->calc_position_cb(is->orig_sk, m, move_time);
    is->m.start_pos = move_get_coord(m, move_time);
    if (is->sp[0].num_pulses)
        is->m.start_pos.x = shaper_axis_position(is, m, 'x', move_time);
    if (is->sp[1].num_pulses)
        is->m.start_pos.y = shaper_axis_position(is, m, 'y', move_time);
    if (is->sp[2].num_pulses)
        is->m.start_pos.z = shaper_axis_position(is, m, 'z', move_time);
    return is->orig_sk->calc_position_cb(is->orig_sk, &is->m, DUMMY_T);
}

// A callback that forwards post_cb call to the original kinematics
static void
shaper_commanded_pos_post_fixup(struct stepper_kinematics *sk)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    is->orig_sk->commanded_pos = sk->commanded_pos;
    is->orig_sk->post_cb(is->orig_sk);
    sk->commanded_pos = is->orig_sk->commanded_pos;
}

static void
shaper_note_generation_time(struct input_shaper *is)
{
    double pre_active = 0., post_active = 0.;
    int ind;
    for (ind = 0; ind < 3; ++ind) {
        struct shaper_pulses *sp = &is->sp[ind];
        if (!(is->sk.active_flags & KIN_FLAGS[ind]) || !sp->num_pulses)
            continue;
        // A map needs the widest window of all its node shapers
        struct shaper_map *map = is->map[ind];
        double pre = map ? map->pre_active : sp->pulses[sp->num_pulses-1].t;
        double post = map ? map->post_active : -sp->pulses[0].t;
        if (pre > pre_active)
            pre_active = pre;
        if (post > post_active)
            post_active = post;
    }
    is->sk.gen_steps_pre_active = pre_active;
    is->sk.gen_steps_post_active = post_active;
}

void __visible
input_shaper_update_sk(struct stepper_kinematics *sk)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    int kin_flags = is->orig_sk->active_flags & (AF_X | AF_Y | AF_Z);
    if (kin_flags == AF_X)
        is->sk.calc_position_cb = shaper_x_calc_position;
    else if (kin_flags == AF_Y)
        is->sk.calc_position_cb = shaper_y_calc_position;
    else if (kin_flags == AF_Z)
        is->sk.calc_position_cb = shaper_z_calc_position;
    else
        is->sk.calc_position_cb = shaper_xyz_calc_position;
    is->sk.active_flags = is->orig_sk->active_flags;
    shaper_note_generation_time(is);
}

int __visible
input_shaper_set_sk(struct stepper_kinematics *sk
                    , struct stepper_kinematics *orig_sk)
{
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    if (orig_sk->active_flags == AF_X)
        is->sk.calc_position_cb = shaper_x_calc_position;
    else if (orig_sk->active_flags == AF_Y)
        is->sk.calc_position_cb = shaper_y_calc_position;
    else if (orig_sk->active_flags == AF_Z)
        is->sk.calc_position_cb = shaper_z_calc_position;
    else if (orig_sk->active_flags & (AF_X | AF_Y | AF_Z))
        is->sk.calc_position_cb = shaper_xyz_calc_position;
    else
        return -1;
    is->sk.active_flags = orig_sk->active_flags;
    is->orig_sk = orig_sk;
    is->sk.commanded_pos = orig_sk->commanded_pos;
    is->sk.last_flush_time = orig_sk->last_flush_time;
    is->sk.last_move_time = orig_sk->last_move_time;
    if (orig_sk->post_cb) {
        is->sk.post_cb = shaper_commanded_pos_post_fixup;
    }
    return 0;
}

int __visible
input_shaper_set_shaper_params(struct stepper_kinematics *sk, char axis
                               , int n, double a[], double t[])
{
    int axis_ind = axis-'x';
    if (axis_ind < 0 || axis_ind >= ARRAY_SIZE(KIN_FLAGS))
        return -1;
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    struct shaper_pulses *sp = &is->sp[axis_ind];
    int status = 0;
    // Ignore input shaper update if the axis is not active
    if (is->orig_sk->active_flags & KIN_FLAGS[axis_ind]) {
        status = init_shaper(n, a, t, sp);
        shaper_note_generation_time(is);
    }
    return status;
}

// Load (or clear, with nx or ny <= 0) a position map for one axis.
// a[] and t[] hold nx*ny shapers of n pulses each, node by node in
// row-major order (node index iy*nx + ix), each in the same format as
// input_shaper_set_shaper_params. band_x/band_y are the zone blend band
// widths in mm; 0 means continuous bilinear blending.
// Must only be called with step generation flushed (as Python does for
// input_shaper_set_shaper_params).
int __visible
input_shaper_set_shaper_map(struct stepper_kinematics *sk, char axis
                            , int nx, int ny, double x0, double dx
                            , double y0, double dy
                            , double band_x, double band_y
                            , int n, double a[], double t[])
{
    int ind = axis - 'x';
    if (ind < 0 || ind > 1)
        return -1;                        // maps are for X and Y only
    struct input_shaper *is = container_of(sk, struct input_shaper, sk);
    // Ignore the map if this stepper does not use the axis
    if (!(is->orig_sk->active_flags & KIN_FLAGS[ind]))
        return 0;
    struct shaper_map *old = is->map[ind];
    if (nx <= 0 || ny <= 0) {
        is->map[ind] = NULL;
        shaper_map_free(old);
        shaper_note_generation_time(is);
        return 0;
    }
    if (nx * ny > SHAPER_MAP_MAX_NODES || n < 1
        || n > ARRAY_SIZE(is->sp[0].pulses)
        || (nx > 1 && !(dx > 0.)) || (ny > 1 && !(dy > 0.))
        || band_x < 0. || band_y < 0.)
        return -1;

    struct shaper_map *map = malloc(sizeof(*map));
    if (!map)
        return -1;
    memset(map, 0, sizeof(*map));
    map->nodes = malloc(sizeof(*map->nodes) * nx * ny);
    if (!map->nodes) {
        free(map);
        return -1;
    }
    map->nx = nx;
    map->ny = ny;
    map->x0 = x0;
    map->y0 = y0;
    map->inv_dx = nx > 1 ? 1. / dx : 0.;
    map->inv_dy = ny > 1 ? 1. / dy : 0.;
    map->band_x = nx > 1 && band_x > 0. ? band_x / dx : 0.;
    map->band_y = ny > 1 && band_y > 0. ? band_y / dy : 0.;
    if (map->band_x > 1.)
        map->band_x = 1.;
    if (map->band_y > 1.)
        map->band_y = 1.;

    int k;
    for (k = 0; k < nx * ny; ++k) {
        struct shaper_pulses *sp = &map->nodes[k];
        if (init_shaper(n, &a[k * n], &t[k * n], sp) < 0) {
            shaper_map_free(map);
            return -1;
        }
        double pre = sp->pulses[sp->num_pulses-1].t;
        double post = -sp->pulses[0].t;
        if (pre > map->pre_active)
            map->pre_active = pre;
        if (post > map->post_active)
            map->post_active = post;
    }

    is->map[ind] = map;
    shaper_map_free(old);
    shaper_note_generation_time(is);
    return 0;
}

struct stepper_kinematics * __visible
input_shaper_alloc(void)
{
    struct input_shaper *is = malloc(sizeof(*is));
    memset(is, 0, sizeof(*is));
    is->m.move_t = 2. * DUMMY_T;
    return &is->sk;
}
