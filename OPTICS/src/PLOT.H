/**********************************************************************/
/******************** PLOT.H : Include file for ***********************/
/******************** MEBS C Graphics routines  ***********************/
/**************** Copyright (C) by MEBS, February 2000  ***************/
/**********************************************************************/


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

void eminit (int lvdu, int lhpg, int leps, double *width, double *height);
void empen (int l);
void emlinewidth( double w);
void emmovp (double x, double y);
void emdrap (double x, double y);
void emmove (double x, double y);
void emdraw (double x, double y);
void emview (double fx1, double fx2, double fy1, double fy2);
void emwind (double x1, double x2, double y1, double y2);
void empt (double x, double y);
void emtext (int lx,int ly,char *strptr);
void emtextp (double x, double y,char *strptr);
void emfin (void);
void emfin1 (int w);
void emshow (void);
void emfont(int size, char* name);


void hpg_setup_(double *paper_width, double *paper_height);
void hpg_pen_(int i);
void hpg_linewidth_( double w);
void hpg_raise_pen(void);
void hpg_lower_pen(void);
void hpg_plot_no_clip(double xp, double yp);
void hpg_move_pen_(double xp, double yp);
void hpg_draw_line_(double xp, double yp);
void hpg_draw_dot_(double xp, double yp);
void hpg_write_string_(char *cptr, int ix, int iy);
void hpg_quit_plot_(void);

void eps_setup_(double *paper_width, double *paper_height);
void eps_pen_(int i);
void eps_linewidth_(double w);
void eps_raise_pen(void);
void eps_lower_pen(void);
void eps_plot_no_clip(double xp, double yp);
void eps_move_pen_(double xp, double yp);
void eps_draw_line_(double xp, double yp);
void eps_draw_dot_(double xp, double yp);
void eps_write_string_(char *cptr, int ix, int iy);
void eps_quit_plot_(void);

void vdusize_(double *width, double *height);
void vdu_setup_(double *width, double *height);
void vdu_pen_(int i);
void vdu_linewidth_(double w);
void vdu_move_pen_(double xp, double yp);
void vdu_draw_line_(double xp, double yp);
void vdu_draw_dot_(double xp, double yp);
void vdu_write_string_(char *cptr, int ix, int iy);
void vdu_set_font_(int size, char* name);
void vdu_write_string_pixel_(char *cptr, double xp, double yp);
void vdu_quit_plot_(int wait);

int vdu_find_line(FILE *file, char *key_word, char *line);
void vdu_remove_trailing_spaces(char *string);



double dmax(double x1, double x2);
double dmin(double x1, double x2);

/**********************************************************************/
/******************** structure definitions  **************************/
/**********************************************************************/


/*  define variables common to the em routines */

#ifndef DEVICE_DATA_STRUC
#define DEVICE_DATA_STRUC
struct device_data
{ int   vdu,hpg,eps;
  double w,h;
};
#endif

#ifndef DEVICE_DATA_STRUC_EXTERN
#define DEVICE_DATA_STRUC_EXTERN
extern struct device_data dev;
#endif

#ifndef WINDOW_DATA_STRUC
#define WINDOW_DATA_STRUC
struct window_data
{ double xa,xb,ya,yb;
  double xp1,yp1;
  double yscale,yshift;
  double xscale,xshift;
};
#endif


#ifndef VIEWPORT_DATA_STRUC
#define VIEWPORT_DATA_STRUC
struct viewport_data
{ double ex1,ex2;
  double ey1,ey2;
};
#endif

/*  define variables common to the hpg routines */

#ifndef HPGL_DATA_STRUC
#define HPGL_DATA_STRUC
struct hpgl_data
{ FILE *fp;
  char filename[120];
  double w,h;
  int down;
  int ipold;
  int icolp[17];
};
#endif


/*  define variables common to the eps routines */

#ifndef EPS_DATA_STRUC
#define EPS_DATA_STRUC
struct eps_data
{ FILE *fp;
  char filename[120];
  double w,h;
  int down;
  int ipold;
  int colour;
  int icolp[17];
};
#endif



/*  define variables common to the vdu routines */

#ifndef VDU_DATA_STRUC
#define VDU_DATA_STRUC
struct vdu_data
{  double xfact,yfact;
   int   ix1,iy1,ix2,iy2,icolor;
   int  vducol[17];
};
#endif




/*  define variables common to the Windows95 vdu routines */

#ifndef WIN95_DATA_STRUC
#define WIN95_DATA_STRUC
struct win95_data
{ FILE *fp;
  double w,h;
  int down;
  int ipold;
  int ncoms, ncoords, npens, ntexts;
  size_t MAXCOMS, MAXCOORDS, MAXPENS, MAXTEXTS;
  char *com;
  double *xcoord;
  double *ycoord;
  char *pen;
  char *texts;
  int icolp[17];
  char viewer_path[244];
  char mvw_path[244];
  char info_path[244];
};
#endif


#ifndef __COLORS
#define __COLORS
enum Basic_Colours
{
  BLUE          = 1,  GREEN        = 2,  CYAN        = 3,   RED        = 4,
  MAGENTA       = 5,  YELLOW       = 6,  BLACK       = 7,   WHITE      = 8
};
#endif

#ifndef ENUM_THICK_COLOURS
#define ENUM_THICK_COLOURS
enum Thick_Colours
{
  THICK_BLUE    = 9,  THICK_GREEN  =10,  THICK_CYAN  =11,  THICK_RED   =12,
  THICK_MAGENTA =13,  THICK_YELLOW =14,  THICK_BLACK =15,  THICK_WHITE =16
};
#endif

