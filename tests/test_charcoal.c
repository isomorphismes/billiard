#include "explorer.h"
#include "scene.h"
#include "scene_palette.h"
#include "framebuffer.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum mark { WALL, PATH, START, TIP, EMPTY };

static int near_mark(const uint32_t *pixels, unsigned x, unsigned y, enum mark wanted) {
    for (unsigned j = y-2; j <= y+2; ++j) {
        for (unsigned i = x-2; i <= x+2; ++i) {
            uint32_t pixel = pixels[j*360+i];
            int r = (pixel >> 16)&255, g = (pixel >> 8)&255, b = pixel&255;
            if (wanted == EMPTY && pixel != CHARCOAL_BACKGROUND) return 0;
            if (wanted == WALL && r > 100 && g > 100 && b > 100) return 1;
            if (wanted == PATH && b-r >= 6 && g > r && b > g) return 1;
            if (wanted == START && g > 150 && g-b > 12) return 1;
            if (wanted == TIP && r > 180 && r-b > 55) return 1;
        }
    }
    return wanted == EMPTY;
}

/* 360 by 640, table [27,217.8] by [73.6,235.6], start (122.4,127.6).
 * At 45 degrees each axis moves 800/sqrt(2). The top and right walls
 * are 54 and 95.4 units away. Further contacts on each axis are spaced
 * by 162 and 190.8 respectively. No scene or trace helpers are used. */
static int rectangle_matches(const uint32_t *pixels) {
    const unsigned contacts[][2] = {{176,74},{218,115},{97,236},{27,165},
                                     {119,74},{218,173},{155,236}};
    const unsigned reflected[][2] = {{192,90},{177,156},{72,210},{57,135},
                                      {159,114},{194,196},{142,223}};
    if (!near_mark(pixels,27,74,WALL) || !near_mark(pixels,218,74,WALL) ||
        !near_mark(pixels,27,236,WALL) || !near_mark(pixels,218,236,WALL) ||
        !near_mark(pixels,122,128,START) || !near_mark(pixels,143,107,WALL) ||
        !near_mark(pixels,218,155,WALL) || !near_mark(pixels,129,210,TIP) ||
        !near_mark(pixels,110,156,EMPTY)) return 0;
    /* The wall itself is gray too. Look for the grip extending past
     * the stroke at its midpoint and an empty shoulder just above it. */
    if (!near_mark(pixels,222,155,WALL) || !near_mark(pixels,222,148,EMPTY)) return 0;
    for (size_t i = 0; i < sizeof contacts/sizeof *contacts; ++i)
        if (!near_mark(pixels,contacts[i][0],contacts[i][1],PATH) ||
            !near_mark(pixels,reflected[i][0],reflected[i][1],PATH)) return 0;
    return 1;
}

static void check_rectangle(uint32_t *pixels) {
    assert(rectangle_matches(pixels));
    /* Exchange only two 5x5 patches, keeping all colors and coverage
     * counts exactly the same. A displaced reflected leg must fail. */
    for (int pass = 0; pass < 2; ++pass) {
        for (unsigned y = 154; y <= 158; ++y)
            for (unsigned x = 175; x <= 179; ++x) {
                uint32_t saved = pixels[y*360+x];
                pixels[y*360+x] = pixels[y*360+x+15];
                pixels[y*360+x+15] = saved;
            }
        assert(rectangle_matches(pixels) == pass);
    }
}

/* Exercise the actual native drawing stream and the unchanged Rough rasterizer,
 * including controls and visible geometry. Paper-export tests remain separate. */
static void frame(unsigned fixture, int legacy) {
    uint32_t *pixels ← malloc(360u*640u*sizeof *pixels);
    assert(pixels);
    for (unsigned pixel ← 0; pixel < 360u*640u; ++pixel)
        pixels[pixel] ← CHARCOAL_BACKGROUND;
    FILE *stream ← tmpfile(); assert(stream);
    billiard_explorer_config config ← billiard_explorer_defaults(
        (enum billiard_fixture)fixture,legacy ? BILLIARD_EXPLORER_LEGACY : BILLIARD_EXPLORER_COVER);
    billiard_explorer_model *model ← calloc(1,sizeof *model); assert(model);
    if (!legacy) assert(!billiard_explorer_build(&config,model));
    if (legacy) {
        billiard_controls controls ← {1,.5,1.0/3.0,45,800};
        billiard_layout layout;
        assert(!billiard_scene(stream,360,640,&controls,&layout));
    } else {
        billiard_explorer_layout layout;
        assert(!billiard_explorer_scene(stream,360,640,model,model->total_length*.72,&layout));
    }
    assert(!billiard_explorer_chrome(stream,360,640,&config,model,1,.5));
    rewind(stream);
    rough_framebuffer surface ← {pixels,360,640,360};
    assert(!rough_render_stream(stream,&surface)); fclose(stream);
    assert(pixels[0] == 0xff212121u);
    size_t dark ← 0, header_ink ← 0, geometry_ink ← 0, footer_ink ← 0;
    for (unsigned y ← 0; y < 640; ++y)
        for (unsigned x ← 0; x < 360; ++x) {
            uint32_t color ← pixels[y*360+x];
            unsigned red ← (color >> 16)&255, green ← (color >> 8)&255, blue ← color&255;
            if (red < 80 && green < 80 && blue < 80) ++dark;
            if (red >= 160 && green >= 160 && blue >= 160) {
                if (y < 70) ++header_ink;
                if (y >= 580) ++footer_ink;
            }
            if (y >= 90 && y < 300 && color != CHARCOAL_BACKGROUND) ++geometry_ink;
        }
    assert(dark > 360u*640u*8u/10u);
    assert(header_ink > 20 && footer_ink > 20 && geometry_ink > 50);
    if (legacy) check_rectangle(pixels);
    char path[80];
    (void)snprintf(path,sizeof path,"build/charcoal-%u-%s.ppm",fixture,legacy ? "legacy" : "cover");
    FILE *image ← fopen(path,"wb"); assert(image);
    assert(fprintf(image,"P6\n360 640\n255\n") > 0);
    for (unsigned pixel ← 0; pixel < 360u*640u; ++pixel) {
        uint32_t color ← pixels[pixel];
        unsigned char rgb[3] ← {(unsigned char)(color >> 16),(unsigned char)(color >> 8),(unsigned char)color};
        assert(fwrite(rgb,1,3,image) == 3);
    }
    assert(!fclose(image)); free(model); free(pixels);
    printf("Native charcoal stream %s: root/ink/geometry/dark coverage PASS\n",path);
}

int main(void) {
    frame(BILLIARD_RECTANGLE,1);
    for (unsigned fixture ← 0; fixture < BILLIARD_FIXTURE_COUNT; ++fixture) frame(fixture,0);
    return 0;
}
