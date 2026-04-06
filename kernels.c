 #include <stdio.h>
 #include <stdlib.h>
 #include <math.h>
 #include "defs.h"

 
 /* 
  * Please fill in the following team struct 
  */
 team_t team = {
     "mofs",              /* Team name */
 
     "Muhammet Ömer Fatih Soylu",     /* First member full name */
     "fatih.soylu@metu.edu.tr",  /* First member email address */
 
     "",                   /* Second member full name (leave blank if none) */
     ""                    /* Second member email addr (leave blank if none) */
 };
 
 /***************
  * BILATERAL FILTER KERNEL
  ***************/
 

 /* Global parameters for bilateral filter */
static int radius = 2;  /* Filter radius (window size is 2*radius+1) */
static double sigma_s = 2.0;  /* Spatial parameter */
static double sigma_r = 50000.0;  /* Range parameter */

static inline int mirror_index(int x, int dim) {
    while (x < 0 || x >= dim) {
        if (x < 0) {
            x = -x;
        }
        if (x >= dim){
            x = 2 * dim - 1 - x;
        }
    }
    return x;
}

static void build_mirror_map(int dim, int r, int *map){
    int i;
    int len = dim + 2 * r;

    for (i = 0; i < len; i++) {
        map[i] = mirror_index(i - r, dim);
    }
}

static double range_lut[65536];
static int range_lut_ready = 0;
static double range_lut_sigma = -1.0;

static void prepare_range_lut(double sigma){

    int i;
    double denom = 2.0 * sigma * sigma;

    if (range_lut_ready && sigma == range_lut_sigma) {
        return;
    }

    for (i = 0; i <= 65535; i++) {
        double di = (double)i;
        range_lut[i] = exp(-(di * di) / denom);
    }

    range_lut_ready = 1;
    range_lut_sigma = sigma;
}

static inline void bilateral_accumulate(const pixel *p, int cr, int cg, int cb,
                                        double spatial_weight,
                                        double *weight_sum,
                                        double *sum_r, double *sum_g, double *sum_b) {

    int dr = cr - (int)p->red;
    int dg = cg - (int)p->green;
    int db = cb - (int)p->blue;
    double w;

    if (dr<0) dr = -dr;
    if (dg<0) dg = -dg;
    if (db<0) db = -db;

    w = spatial_weight * range_lut[dr] * range_lut[dg] * range_lut[db];
    *weight_sum += w;
    *sum_r += p->red * w;
    *sum_g += p->green * w;
    *sum_b += p->blue * w;
}
 
 /* 
  * naive_bilateral - The naive baseline version of bilateral filter 
  */
 char naive_bilateral_descr[] = "naive_bilateral: Naive baseline implementation";
 void naive_bilateral(int dim, pixel *src, pixel *dst) 
 {
     int i, j, u, v;
     int src_i, src_j;
     double sum_r, sum_g, sum_b;
     double weight_sum;
     double spatial_weight, range_weight, weight;
     double dist_sq, color_diff_sq;
     double two_sigma_s_sq = 2.0 * sigma_s * sigma_s;
     double two_sigma_r_sq = 2.0 * sigma_r * sigma_r;
 
     for(i = 0; i < dim; i++) {
         for(j = 0; j < dim; j++) {
             sum_r = sum_g = sum_b = 0.0;
             weight_sum = 0.0;
             
             for(u = -radius; u <= radius; u++) {
                 for(v = -radius; v <= radius; v++) {
                     src_i = i + u;
                     src_j = j + v;
                     
                     /* Mirror padding at boundaries */
                     if(src_i < 0) src_i = -src_i;
                     if(src_i >= dim) src_i = 2*dim - 1 - src_i;
                     if(src_j < 0) src_j = -src_j;
                     if(src_j >= dim) src_j = 2*dim - 1 - src_j;
                     
                     /* Spatial weight */
                     dist_sq = u*u + v*v;
                     spatial_weight = exp(-dist_sq / two_sigma_s_sq);
                     
                     /* Range weight (using L2 norm of RGB difference) */
                     color_diff_sq = ((double)src[RIDX(i, j, dim)].red - 
                                      (double)src[RIDX(src_i, src_j, dim)].red) *
                                     ((double)src[RIDX(i, j, dim)].red - 
                                      (double)src[RIDX(src_i, src_j, dim)].red) +
                                     ((double)src[RIDX(i, j, dim)].green - 
                                      (double)src[RIDX(src_i, src_j, dim)].green) *
                                     ((double)src[RIDX(i, j, dim)].green - 
                                      (double)src[RIDX(src_i, src_j, dim)].green) +
                                     ((double)src[RIDX(i, j, dim)].blue - 
                                      (double)src[RIDX(src_i, src_j, dim)].blue) *
                                     ((double)src[RIDX(i, j, dim)].blue - 
                                      (double)src[RIDX(src_i, src_j, dim)].blue);

                     range_weight = exp(-color_diff_sq / two_sigma_r_sq);
                     weight = spatial_weight * range_weight;
                     weight_sum += weight;
                     sum_r += src[RIDX(src_i, src_j, dim)].red * weight;
                     sum_g += src[RIDX(src_i, src_j, dim)].green * weight;
                     sum_b += src[RIDX(src_i, src_j, dim)].blue * weight;
                 }
             }
             dst[RIDX(i, j, dim)].red = (unsigned short)(sum_r / weight_sum);
             dst[RIDX(i, j, dim)].green = (unsigned short)(sum_g / weight_sum);
             dst[RIDX(i, j, dim)].blue = (unsigned short)(sum_b / weight_sum);
         }
     }
 }
 
 /* 
  * My optimized version of bilateral filter
  */
char bilateral_descr[] = "bilateral: My optimized version";
void bilateral(int dim, pixel *src, pixel *dst) {
    int i, j, u, v;
    int r = radius;
    int map[dim + 2 * r];
    double spatial[5][5];
    double inv_two_sigma_s_sq = 1.0 / (2.0 * sigma_s * sigma_s);

    prepare_range_lut(sigma_r);
    build_mirror_map(dim, r, map);

    for (u = -r; u <= r; u++) {
        for (v = -r; v <= r; v++) {
            double dist_sq = (double)(u * u + v * v);
            spatial[u + r][v + r] = exp(-dist_sq * inv_two_sigma_s_sq);
        }
    }

    for (i = 0; i < dim; i++) {
        int r0 = map[i];
        int r1 = map[i+ 1];
        int r2 = map[i+ 2];
        int r3 = map[i+ 3];
        int r4 = map[i+ 4];
        pixel *row0 = src + r0 * dim;
        pixel *row1 = src + r1 * dim;
        pixel *row2 = src + r2 * dim;
        pixel *row3 = src + r3 * dim;
        pixel *row4 = src + r4 * dim;
        pixel *dst_row = dst + i * dim;

        for (j = 0; j < dim; j++) {
            int c0 = map[j];
            int c1 = map[j + 1];
            int c2 = map[j + 2];
            int c3 = map[j + 3];
            int c4 = map[j + 4];

            pixel center = src[RIDX(i, j, dim)];
            int cr = (int)center.red;
            int cg = (int)center.green;
            int cb = (int)center.blue;

            double sum_r = 0.0;
            double sum_g = 0.0;
            double sum_b = 0.0;
            double weight_sum = 0.0;
            bilateral_accumulate(&row0[c0], cr, cg, cb, spatial[0][0], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row0[c1], cr, cg, cb, spatial[0][1], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row0[c2], cr, cg, cb, spatial[0][2], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row0[c3], cr, cg, cb, spatial[0][3], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row0[c4], cr, cg, cb, spatial[0][4], &weight_sum, &sum_r, &sum_g, &sum_b);

            bilateral_accumulate(&row1[c0], cr, cg, cb, spatial[1][0], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row1[c1], cr, cg, cb, spatial[1][1], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row1[c2], cr, cg, cb, spatial[1][2], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row1[c3], cr, cg, cb, spatial[1][3], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row1[c4], cr, cg, cb, spatial[1][4], &weight_sum, &sum_r, &sum_g, &sum_b);

            bilateral_accumulate(&row2[c0], cr, cg, cb, spatial[2][0], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row2[c1], cr, cg, cb, spatial[2][1], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row2[c2], cr, cg, cb, spatial[2][2], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row2[c3], cr, cg, cb, spatial[2][3], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row2[c4], cr, cg, cb, spatial[2][4], &weight_sum, &sum_r, &sum_g, &sum_b);

            bilateral_accumulate(&row3[c0], cr, cg, cb, spatial[3][0], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row3[c1], cr, cg, cb, spatial[3][1], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row3[c2], cr, cg, cb, spatial[3][2], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row3[c3], cr, cg, cb, spatial[3][3], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row3[c4], cr, cg, cb, spatial[3][4], &weight_sum, &sum_r, &sum_g, &sum_b);

            bilateral_accumulate(&row4[c0], cr, cg, cb, spatial[4][0], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row4[c1], cr, cg, cb, spatial[4][1], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row4[c2], cr, cg, cb, spatial[4][2], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row4[c3], cr, cg, cb, spatial[4][3], &weight_sum, &sum_r, &sum_g, &sum_b);
            bilateral_accumulate(&row4[c4], cr, cg, cb, spatial[4][4], &weight_sum, &sum_r, &sum_g, &sum_b);

            dst_row[j].red = (unsigned short)(sum_r /weight_sum);
            dst_row[j].green = (unsigned short)(sum_g /weight_sum);
            dst_row[j].blue = (unsigned short)(sum_b /weight_sum);
        }
    }
}
 
 
 void register_bilateral_functions() 
 {
     add_bilateral_function(&naive_bilateral, naive_bilateral_descr);   
     add_bilateral_function(&bilateral, bilateral_descr);   
 }
 
 
 /***************
  * BOX BLUR KERNEL
  **************/

 
 /* Global parameter for box blur */
static int blur_radius = 2;  /* Filter radius (window size is 2*radius+1) */
static int *blur_tmp = NULL;
static int *blur_col = NULL;
static size_t blur_tmp_cap = 0;
static int blur_col_cap = 0;

static int ensure_blur_workspace(int dim) {
    size_t pixels = (size_t)dim * (size_t)dim;
    int *new_tmp = NULL;
    int *new_col = NULL;

    if (pixels > blur_tmp_cap) {
        new_tmp = (int*)malloc(sizeof(int) * 3 * pixels);
        if (!new_tmp) {
            return 0;
        }
    }

    if (dim > blur_col_cap) {
        new_col = (int*)malloc(sizeof(int) * 3 * (size_t)dim);
        if (!new_col) {
            free(new_tmp);
            return 0;
        }
    }

    if (new_tmp) {
        free(blur_tmp);
        blur_tmp = new_tmp;
        blur_tmp_cap = pixels;
    }

    if (new_col) {
        free(blur_col);
        blur_col = new_col;
        blur_col_cap = dim;
    }

    return 1;
}
 
 /*
  * naive_blur - The naive baseline version of box blur 
  */
 char naive_blur_descr[] = "naive_blur: Naive baseline implementation";
 void naive_blur(int dim, pixel *src, pixel *dst) 
 {
     int i, j, u, v;
     int src_i, src_j;
     int sum_r, sum_g, sum_b;
     int window_size = 2 * blur_radius + 1;
     int window_area = window_size * window_size;
 
     for(i = 0; i < dim; i++) {
         for(j = 0; j < dim; j++) {
             sum_r = sum_g = sum_b = 0;
             
             for(u = -blur_radius; u <= blur_radius; u++) {
                 for(v = -blur_radius; v <= blur_radius; v++) {
                     src_i = i + u;
                     src_j = j + v;
                     
                     /* Mirror padding at boundaries */
                     if(src_i < 0) src_i = -src_i;
                     if(src_i >= dim) src_i = 2*dim - 1 - src_i;
                     if(src_j < 0) src_j = -src_j;
                     if(src_j >= dim) src_j = 2*dim - 1 - src_j;
                     
                     sum_r += src[RIDX(src_i, src_j, dim)].red;
                     sum_g += src[RIDX(src_i, src_j, dim)].green;
                     sum_b += src[RIDX(src_i, src_j, dim)].blue;
                 }
             }
             
             dst[RIDX(i, j, dim)].red = (unsigned short)(sum_r / window_area);
             dst[RIDX(i, j, dim)].green = (unsigned short)(sum_g / window_area);
             dst[RIDX(i, j, dim)].blue = (unsigned short)(sum_b / window_area);
         }
     }
 }
 
 /*
  * My optimized version of box blur
  */
char blur_descr[] = "blur: My optimized version";
void blur(int dim, pixel *src, pixel *dst) {

    int i, j, k;
    int r = blur_radius;
    int window_size = 2 * r + 1;
    int window_area = window_size * window_size;
    int map[dim + 2 * blur_radius];
    size_t pixels = (size_t)dim * (size_t)dim;
    int *tmp_r;
    int *tmp_g;
    int *tmp_b;
    int *col_r;
    int *col_g;
    int *col_b;

    if (!ensure_blur_workspace(dim)) {
        naive_blur(dim, src, dst);
        return;
    }

    tmp_r = blur_tmp;
    tmp_g = blur_tmp + pixels;
    tmp_b = blur_tmp + 2 * pixels;
    col_r = blur_col;
    col_g = blur_col + dim;
    col_b = blur_col + 2 * dim;

    build_mirror_map(dim, r, map);

    for (i = 0; i < dim; i++) {
        int base = i * dim;
        pixel *row = src + base;
        int sum_r = 0;
        int sum_g = 0;
        int sum_b = 0;

        for (k = 0; k < window_size; k++) {
            pixel p = row[map[k]];
            sum_r += p.red;
            sum_g += p.green;
            sum_b += p.blue;
        }

        tmp_r[base] = sum_r;
        tmp_g[base] = sum_g;
        tmp_b[base] = sum_b;

        for (j = 1; j < dim; j++) {
            int add_idx = map[j + 2 * r];
            int sub_idx = map[j - 1];
            pixel p_add = row[add_idx];
            pixel p_sub = row[sub_idx];

            sum_r += (int)p_add.red - (int)p_sub.red;
            sum_g += (int)p_add.green - (int)p_sub.green;
            sum_b += (int)p_add.blue - (int)p_sub.blue;

            tmp_r[base + j] = sum_r;
            tmp_g[base + j] = sum_g;
            tmp_b[base + j] = sum_b;
        }
    }

    for (j = 0; j < dim; j++) {
        int sum_r = 0;
        int sum_g = 0;
        int sum_b = 0;

        for (k = 0; k < window_size; k++) {
            int row = map[k];
            int idx = row * dim + j;
            sum_r += tmp_r[idx];
            sum_g += tmp_g[idx];
            sum_b += tmp_b[idx];
        }

        col_r[j] = sum_r;
        col_g[j] = sum_g;
        col_b[j] = sum_b;
    }

    for (j = 0; j < dim; j++) {
        dst[j].red = (unsigned short)(col_r[j] / window_area);
        dst[j].green = (unsigned short)(col_g[j] / window_area);
        dst[j].blue = (unsigned short)(col_b[j] / window_area);
    }

    for (i = 1; i < dim; i++) {
        int add_row = map[i + 2 *r];
        int sub_row = map[i - 1];
        int add_base = add_row * dim;
        int sub_base = sub_row * dim;
        pixel *out = dst + i * dim;

        for (j = 0; j < dim; j++) {
            col_r[j] += tmp_r[add_base + j] - tmp_r[sub_base + j];
            col_g[j] += tmp_g[add_base + j] - tmp_g[sub_base + j];
            col_b[j] += tmp_b[add_base + j] - tmp_b[sub_base + j];

            out[j].red = (unsigned short)(col_r[j] / window_area);
            out[j].green = (unsigned short)(col_g[j] / window_area);
            out[j].blue = (unsigned short)(col_b[j] / window_area);
        }
    }
}
 
 
 
 void register_blur_functions() {
     add_blur_function(&blur, blur_descr);
     add_blur_function(&naive_blur, naive_blur_descr);
 }
 
 
