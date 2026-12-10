/* #define DMAXMIN */

/***************************************************************/
/*    Device independent graphics subroutines written in C     */
/*         for interfacing MEBS plotting programs with         */
/*       a graphics terminal and a hard-copy output device     */
/*                                                             */
/*           Copyright (C) by MEBS, January  1995             */
/***************************************************************/

/*   set include files  */

#include "plot.h"

struct window_data win={0.,1.,0.,1.,0.,0.,1.,0.,1.,0.};
struct viewport_data vp={0.,1.,0.,1.};
struct device_data dev;

/****** DEVICE INDEPENDENT ROUTINES *********/

/************************************************************************/
/************************************************************************/

void eminit (int ivdu, int ihpg, int ieps, double *width, double *height)

/*  for defining width & height of plot & for initializing output hardware */

{
		/* switch on graphics terminal device if required */

	if(ivdu)
		dev.vdu = 1;  
	else
		dev.vdu = 0;

		/* switch on hpgl plotter device if required */
	if(ihpg)
		dev.hpg = 1;  
	else
		dev.hpg = 0;

		/* switch on encapsulated postscript output if required */
	if(ieps)
		dev.eps = 1;  
	else
		dev.eps = 0;

		/* set width and height of plot (in metres) */
	*width  = 0.24;
	*height = 0.18;

		/* store values of device width and height */
	dev.w = *width;
	dev.h = *height;

         /* initialize graphics terminal & pen plotter (if required) */
	if (dev.hpg) hpg_setup_(width,height);
	if (dev.eps) eps_setup_(width,height);
	if (dev.vdu) vdu_setup_(width,height);
}

/************************************************************************/
/************************************************************************/

void empen (int pen)

/* for selecting a pen */

{
		/*  select active pen colour on graphics terminal & pen plotter */
	if (dev.hpg) hpg_pen_(pen);
	if (dev.eps) eps_pen_(pen);
	if (dev.vdu) vdu_pen_(pen);
}


/************************************************************************/
/************************************************************************/

void emlinewidth( double w)

/* for setting the linewidth for drawing line segments */

{
  if (dev.hpg) hpg_linewidth_(w);
  if (dev.eps) eps_linewidth_(w);
  if (dev.vdu) vdu_linewidth_(w);
}

/************************************************************************/
/************************************************************************/

void emmovp (double x, double y)

/* for moving physically to the point (x,y) */
/* the coordinates (x,y) are specified in user units */

{
	double xp, yp;

	xp = x * win.xscale + win.xshift;  /* (xp,yp)= absolute coordinates */
	yp = y * win.yscale + win.yshift;  /*              (in metres)      */

         
	if (dev.hpg) hpg_move_pen_(xp,yp);  /* move to (xp,yp) on the plotter */
	if (dev.eps) eps_move_pen_(xp,yp);  /* move to (xp,yp) on the plotter */
	if (dev.vdu) vdu_move_pen_(xp,yp);  /* move to (xp,yp) on the screen */
}

/************************************************************************/
/************************************************************************/

void emdrap (double x, double y)

/* for drawing physically straight line from current position to point (x,y) */
/* coordinates (x,y) are specified in user units */

{
	double xp, yp;

	xp = x * win.xscale + win.xshift;  /* (xp,yp)= absolute coordinates */
	yp = y * win.yscale + win.yshift;  /*              (in metres)      */
         
	if (dev.hpg) hpg_draw_line_(xp,yp);  /* draw to (xp,yp) on the plotter */
	if (dev.eps) eps_draw_line_(xp,yp);  /* draw to (xp,yp) on the plotter */
	if (dev.vdu) vdu_draw_line_(xp,yp);  /* draw to (xp,yp) on the screen */
}


/************************************************************************/
/************************************************************************/

void emmove (double x, double y)

/* for moving to the point (x,y) */
/* the coordinates (x,y) are specified in user units */

{
	/*  store the coordinates (x,y) in win.(xp1,yp1) */

	win.xp1 = x;
	win.yp1 = y;

	/*  if (xp1,yp1) is inside window, move physically to point (xp1,yp1)  */
	if (	win.xp1>=win.xa && win.xp1<=win.xb && 
			win.yp1>=win.ya && win.yp1<=win.yb)
				emmovp (win.xp1, win.yp1);
}

/************************************************************************/
/************************************************************************/

	void emdraw (double x, double y)

/* for drawing a straight line from current position to point (x,y) */

{
	int   clip;             /* flag if part of line is outside window */
	double x1, y1, x2, y2;   /* copies of start & end points */
	double xa, ya, xb, yb;   /* copies of window edges */
	double dx, dy;           /* length of line in x & y      */

	/* the coordinates (x,y) are specified in user units and the line */
	/* is clipped at the edges of the window win.(xa,xb,ya,yb) */

	x1 = win.xp1;       /*  copy initial coordinates into (x1,y1) */
	y1 = win.yp1;
	
	x2 = x;            /*  copy final coordinates into (x2,y2)   */
	y2 = y;
	
	win.xp1 = x2;       /*  save final coordinates in (xp1,yp1)   */
	win.yp1 = y2;
	
	/* clip (x1,y1) and (x2,y2) to edges of window (xa,xb,ya,yb),
	   and return if line lies entirely outside window.
	   if the beginning of the line gets clipped, set clip=.true. */
	
	clip = 0;
	dx = x2-x1;
	dy = y2-y1;

	xa = win.xa;
	xb = win.xb;      /* copy window coordinates */
	ya = win.ya;
	yb = win.yb;

	if (x1 <= x2) {                  /* line goes left to right in x */
		if (x2<xa || x1>xb) return;   /* line outside window */
		if (x1 < xa) {                /* start outside l.h. x-edege */
			clip = 1;
			y1 = y1 + (xa-x1)*dy/dx;   /* y-intercept of line & l.h. x-edge */
			x1 = xa;
		}
	   if (x2 > xb) {                /* end outside r.h. x-edege */
			y2 = y2 - (x2-xb)*dy/dx;   /* y-intercept of line & r.h. x-edge */
			x2 = xb;
		}
	}else{                           /* line goes right to left in x */
		if (x1<xa || x2>xb) return;   /* line outside window */
		if (x2 < xa) {                /* end outside l.h. x-edege */
			y2 = y2 + (xa-x2)*dy/dx;   /* y-intercept of line & l.h. x-edge */
			x2 = xa;
		}
		if (x1 > xb) {                /* start outside r.h. x-edege */
			clip = 1;
			y1 = y1- (x1-xb)*dy/dx;    /* y-intercept of line & l.h. x-edge */
			x1 = xb;
		}
	}
	
	if (y1 <= y2) {						/* line goes bottom to top in y */
		if (y2<ya || y1>yb) return;	/* line outside window */
		if (y1<ya) {						/* start outside lower y-edege */
			clip = 1;
			x1 = x1 + (ya-y1)*dx/dy;	/* x-intercept of line & lower y-edge */
			y1 = ya;
		}
		if (y2>yb) {						/* end outside upper y-edege */
			x2 = x2 - (y2-yb)*dx/dy;	/* x-intercept of line & top y-edge */
			y2 = yb;
		}
	}else{									/* line goes top to bottom in y */
		if (y1<ya || y2>yb) return;	/* line outside window */
		if (y2<ya) {						/* end outside lower y-edege */
			x2 = x2 + (ya-y2)*dx/dy;	/* x-intercept of line & lower y-edge */
			y2 = ya;
		}
		if (y1>yb) {						/* start outside top y-edege */
			clip = 1;
			x1 = x1- (y1-yb)*dx/dy;		/* x-intercept of line & top y-edge */
			y1 = yb;
		}
	}
	
	/* if beginning of line has been clipped, move physically to point (x1,y1) */
	
	if (clip) emmovp (x1, y1);
	
	/* draw a line physically to the final point (x2,y2) */
	
	emdrap ( x2,  y2);
}

/************************************************************************/
/************************************************************************/

void emview (double fx1, double fx2, double fy1, double fy2)

/* for defining a viewport 														*/
/* fx1,fx2,fy1,fy2 = fractional values between 0.0 and 1.0 				*/
/*                   which define the fractional area of the screen	*/
/*                   for the viewport											*/
 
 
{
	double fmin_x, fmin_y, fmin;
	double fmax_x, fmax_y, fmax;

	/* check that fx1,fx2,fy1,fy2 have permitted values */

	fmin_x = dmin(fx1,fx2);
	fmin_y = dmin(fy1,fy2);
	fmin   = dmin(fmin_x, fmin_y);

	fmax_x = dmax(fx1,fx2);
	fmax_y = dmax(fy1,fy2);
	fmax   = dmax(fmax_x, fmax_y);

	if (fmin < 0.0 || fmax > 1.0){
   	printf("\n\nERROR - arguments for emview must be in range 0-1");
		printf("\n\n Report this error to MEBS, with data\n");
	   exit(1);
	}

	/* store corners of viewport in vp.(ex1,ex2,ey1,ey2) */
	vp.ex1 = fx1;
	vp.ex2 = fx2;
	vp.ey1 = fy1;
	vp.ey2 = fy2;

	/* compute scaling factors and shifts for mapping user window */
	/*	into absolute coordinates in metres */

	win.xscale = (vp.ex2-vp.ex1)*dev.w/(win.xb-win.xa);
	win.yscale = (vp.ey2-vp.ey1)*dev.h/(win.yb-win.ya);
	win.xshift = vp.ex1 * dev.w - win.xa * win.xscale;
	win.yshift = vp.ey1 * dev.h - win.ya * win.yscale;
}

/************************************************************************/
/************************************************************************/

void emwind (double x1, double x2, double y1, double y2)

/* for defining graphics window & mapping it to area of graphics devices */

/* x1 = minimum x-coordinate in user units 							*/
/* x2 = maximum x-coordinate in user units 							*/
/* y1 = minimum y-coordinate in user units 							*/
/* y2 = maximum y-coordinate in user units 							*/
/* these arguments must be such that   x2 > x1  and  y2 > y1	*/

/* any subsequent calls to 'move(x,y)' or 'draw(x,y)'								*/
/* will be appropriately mapped into the rectangle bounded by x1,x2,y1,y2	*/

/* the subroutine also sets x1,x2,y1,y2, as 'soft clip' limits,	*/
/* i.e. any subsequent calls to 'draw(x,y)' will be clipped at		*/
/* the boundary of the rectangle defined by x1,x2,y1,y2  			*/

{
	/* check that   x2 > x1   and   y2 > y1 */

	if (x2 <= x1 || y2 <= y1) 
	{
	printf(" error - subroutine emwind has illegal arguments\n");
	printf(" x2 must be greater than x1 and");
	printf(" y2 must be greater than y1\n");
	exit(1);
	}

	/* store coordinates of window */
	win.xa = x1;
	win.xb = x2;
	win.ya = y1;
	win.yb = y2;

	/* compute scaling factors and shifts for mapping user window
		into absolute coordinates in metres   */

	win.xscale = (vp.ex2-vp.ex1)*dev.w/(win.xb-win.xa);
	win.yscale = (vp.ey2-vp.ey1)*dev.h/(win.yb-win.ya);
	win.xshift = vp.ex1*dev.w - win.xa*win.xscale;
	win.yshift = vp.ey1*dev.h - win.ya*win.yscale;

}

/************************************************************************/
/************************************************************************/

void empt (double x, double y)

/* for plotting a point */
/* (x,y) = user coordinates at which point is to be plotted */

{
	double xp, yp;

	/* if (x,y) is outside the window, return */
	if (x<win.xa || x>win.xb || y<win.ya || y>win.yb) return;

	xp = x * win.xscale + win.xshift;  /* (xp,yp)= absolute coordinates */
	yp = y * win.yscale + win.yshift;  /*              (in metres)      */

	if (dev.hpg) hpg_draw_dot_(xp,yp);   /* plot point on pen plotter       */
	if (dev.eps) eps_draw_dot_(xp,yp);   /* plot point on pen plotter       */
	if (dev.vdu) vdu_draw_dot_(xp,yp);   /* plot point on graphics terminal */
}

/************************************************************************/
/************************************************************************/

void emtext (int ix, int iy, char *strptr)

/* for writing out a text string  */

/* ix = column number where text is to start (must be in range 1-80) */
/* iy = row    number where text is to start (must be in range 1-40) */
/* strptr = base address of string of up to 80 characters	  			*/
/* the text string is truncated if it would extend beyond column 80 */

{
	char s[81];
	int len=0;


	//  check that ix and iy have permitted values,
        //  and ignore this text string if they don't

	if (ix<1 || ix>80)  return;
	if (iy<1 || iy>40)  return;


	/* make a NULL-terminated copy of string with carriage returns removed */
	/* also terminate any string at right edge of screen                   */
	while(*strptr != '\0' && (len+ix-1) <= 80)
	{
		s[len] = *strptr;
		if(s[len] != '\n') ++len;
		strptr++;
	}
	s[len] = 0;

	/* do nothing if zero length string */
	if(len == 0) return;

	if (dev.hpg) hpg_write_string_(s, ix, iy);    /* write string to HPGL file */
	if (dev.eps) eps_write_string_(s, ix, iy);    /* write string to EPS  file  */
	if (dev.vdu) vdu_write_string_(s, ix, iy);    /* write string to terminal */
}

/************************************************************************/
/************************************************************************/

void emfont(int size, char* name)
{
	if (dev.vdu) vdu_set_font_(size, name);    /* write font to terminal */
}


/************************************************************************/
/************************************************************************/

void emtextp (double x, double y, char *strptr)

/* for writing out a text string starting at any screen pixel position */

/* x = pixel column number where text is to start */
/* y = pixel row    number where text is to start */
/* strptr = base address of string of up to 80 characters	  			*/
/* the text string is truncated if it would extend beyond column 80 */

{
	char s[81];
	int len=0;


	/* make a NULL-terminated copy of string with carriage returns removed */
	while(*strptr != '\0')
	{
		s[len] = *strptr;
		if(s[len] != '\n') ++len;
		strptr++;
	}
	s[len] = 0;

	/* do nothing if zero length string */
	if(len == 0) return;


	double xp, yp;

	/* if (x,y) is outside the window, return */
	if (x<win.xa || x>win.xb || y<win.ya || y>win.yb) return;

	xp = x * win.xscale + win.xshift;  /* (xp,yp)= absolute coordinates */
	yp = y * win.yscale + win.yshift;  /*              (in metres)      */


//	if (dev.hpg) hpg_write_string_(s, ix, iy);    /* write string to HPGL file */
//	if (dev.eps) eps_write_string_(s, ix, iy);    /* write string to EPS  file  */
	if (dev.vdu) vdu_write_string_pixel_(s, xp, yp);    /* write string to terminal */
}

/************************************************************************/
/************************************************************************/

void emfin1 (int wait)

/* for terminating the plot */
/* If w = 1, waits for user to press a key before clearing the screen */
/* If w = 0, clears the screen without waiting for user's OK */


{
	if (dev.vdu) vdu_quit_plot_(wait);    /* terminate plot on graphics terminal */
	if (dev.eps) eps_quit_plot_();  		  /* terminate plot on pen plotter       */
	if (dev.hpg) hpg_quit_plot_();  		  /* terminate plot on pen plotter       */
}	

/************************************************************************/
/************************************************************************/

void emfin ()

/* for terminating the plot */
/* Always waits for user to press a key before clearing the screen */

{
	int wait=1;
	if (dev.vdu) vdu_quit_plot_(wait);    /* terminate plot on graphics terminal */
	if (dev.eps) eps_quit_plot_();  		  /* terminate plot on pen plotter       */
	if (dev.hpg) hpg_quit_plot_();  		  /* terminate plot on pen plotter       */
}	


/************************************************************************/
/************************************************************************/

void emshow ()

/* for displaying the plot */
/* this is used for systms that prepare and display the plot in two steps */
/* e.g. Windows 95 */

{
	int wait=-1;
	if (dev.vdu) vdu_quit_plot_(wait);    /* terminate plot on graphics terminal */
	if (dev.eps) eps_quit_plot_();  		  /* terminate plot on pen plotter       */
	if (dev.hpg) hpg_quit_plot_();  		  /* terminate plot on pen plotter       */
}	



/* define dmax & dmin if not already done so */

#ifndef DMAXMIN
#define DMAXMIN

/************************************************************************/
/************************************************************************/

double dmax(double x1, double x2)

/* returns the larger of the two given double arguments */

{
	double xmax;

	xmax = (x1 > x2) ? x1 : x2;

	return xmax;
}


/************************************************************************/
/************************************************************************/

double dmin(double x1, double x2)

/* returns the smaller of the two given double arguments */

{
	double xmin;

	xmin = (x1 < x2) ? x1 : x2;

	return xmin;
}

#endif

