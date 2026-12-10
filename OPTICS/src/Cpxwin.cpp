/************************************************************************/
/*    cpxwin.cpp                                                        */
/*                                                                      */
/*  Graphical interface between MEBS electron optics                    */
/*  software written in C++ and a UNIX based workstation,               */
/*  UNIX and XWindows graphics software.                                */
/*                                                                      */
/*  written by John Rouse, April   1994.                                */
/*  updated by John Rouse, December 1997.                               */
/*  (C) MEBS Ltd. 1997                                                  */
/*                                                                      */
/************************************************************************/

/************************************************************************/
/** Adjust the following defines to suit the compiler swiches  **********/
/************************************************************************/

#define CPLUSPLUS
#define ANSI
#define SUSPEND_PLOT

/************************************************************************/
/************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <X11/Xlib.h>
#include <X11/Xutil.h>

void vdusize_(
#ifdef ANSI
double *width, double *height
#endif
);

void vdu_setup_(
#ifdef ANSI
double *width, double *height
#endif
);

void vdu_pen_(
#ifdef ANSI
int i
#endif
);

void vdu_move_pen_(
#ifdef ANSI
double xp, double yp
#endif
);

void vdu_draw_line_(
#ifdef ANSI
double xp, double yp
#endif
);

void vdu_draw_dot_(
#ifdef ANSI
double xp, double yp
#endif
);

void vdu_write_string_(
#ifdef ANSI
char *cptr, int ix,int iy
#endif
);

void vdu_quit_plot_(
#ifdef ANSI
int wait
#endif
);

void vdu_suspend_plot(
#ifdef ANSI
void
#endif
);

void vdu_linewidth_(
#ifdef ANSI
double w
#endif
);

int SetUpVisual(
#ifdef ANSI
Display *display,
int screen,
Visual **visual,
int *depth
#else
display, screen, visual, depth
#endif
);

unsigned long AllocNamedColor(
#ifdef ANSI
Display *display,
Colormap  colormap,
char colorname[],
unsigned long default_color
#else
display,
colormap,
colorname,
default_color
#endif
);

int SetUpColormap(
#ifdef ANSI
Display *display,
int screen,
Window window,
Visual *visual,
Colormap *colormap
#else
display,
screen,
window,
visual,
colormap
#endif
);


XFontStruct *LoadFont(
#ifdef ANSI
Display *display,
char font_name[],
char fallback_font_name[]
#else
display,
font_name,
fallback_font_name
#endif
);


int FontHeight(
#ifdef ANSI
XFontStruct *font_struct
#else
font_struct
#endif
);


void SetClassHints(
#ifdef ANSI
Display *display,
Window window,
char *res_name,
char *res_class
#else
display,
window,
res_name,
res_class
#endif
);


Display *ConnectToServer(
#ifdef ANSI
char display_name[],
int *screen,
Window *rootwindow
#else
display_name,
screen,
rootwindow
#endif
);


GC CreateGC(
#ifdef ANSI
Display *display,
Drawable  drawable,
unsigned long forecolor,
unsigned long  backcolor
#else
display,
drawable,
forecolor,
backcolor
#endif
);

void SetSizeHints(
#ifdef ANSI
Display *display,
Window window,
int x,
int y,
int width,
int height
#else
display,
window,
x,
y,
width,
height
#endif
);

void FillSizeHints(
#ifdef ANSI
int x,
int y,
int width,
int height,
XSizeHints *sizehints
#else
x,
y,
width,
height,
sizehints
#endif
);

Window OpenWindow(
#ifdef ANSI
Display *display,
Window parent,
int x,
int y,
int width,
int height,
unsigned long bordercolor,
unsigned long backcolor,
unsigned long event_mask,
Visual *visual
#else
display,
parent,
x,
y,
width,
height,
bordercolor,
backcolor,
event_mask,
visual
#endif
);


void SetStandardHints(
#ifdef ANSI
Display *display,
Window window,
char app_name[],
char wind_name[],
int x,
int y,
int width,
int height
#else
display,
window,
app_name[],
wind_name[],
x,
y,
width,
height
#endif
);


void SetWindowName(
#ifdef ANSI
Display *display,
Window window,
char  name[]
#else
display,
window,
name
#endif
);

void SetWMHints(
#ifdef ANSI
Display *display,
Window window,
int initial_state
#else
display,
window,
initial_state
#endif
);



/*****************************************/
/************  global variables **********/
/*****************************************/

static Display *display;
static Window   window;
static GC       gc;

int window_width_in_pixels = 720;

static double window_width;
static double window_height;
static double pixel_scale;
static double    x1,y1;

/* Global Colors */
unsigned long  black, white, red;
unsigned long  green, blue, magenta;
unsigned long  orange, brown;


/************************************************************************/
/************************************************************************/

void vdu_suspend_plot()
{
  Window text_window;
  Window current_window;
  int current_revert_to;

/* If Focus is still on the Graphics Window, reset it to the Text Window */

  XGetInputFocus( display, &current_window, &current_revert_to);

  if(current_window == window){
    if(sscanf(getenv("WINDOWID"),"%u",&text_window) == 1){
      XSetInputFocus( display,
		      text_window,
		      RevertToPointerRoot,
		      CurrentTime );
      XFlush( display);
    }
  }

}

/************************************************************************/
/************************************************************************/

void vdu_setup_(
#ifdef ANSI
double *w, double *h
#else
w,h
#endif
)

#ifndef ANSI
double *w;
double *h;
#endif

/* for setting the graphics mode on the vdu */

{
    Window       rootwindow;
    Visual      *visual = CopyFromParent;
    XEvent       event;
    Colormap     colormap;
    XFontStruct *font_struct;
    int          screen, x, y, width, height, count, depth, status;
    char        *cptr = "MEBS Plot Window";

    /* Connect to default server */
    display = ConnectToServer( (char *)NULL, &screen, &rootwindow );

    /* Find a pseudoColor visual for our window & quit if not found */
    status = SetUpVisual( display, screen, &visual, &depth );

    if (status != True )
    {
      fprintf( stderr, "Error in finding a PseudoColor visual. \n");
      XCloseDisplay( display );
      exit(1);
    }

    /*  Create a Window on the Display  */

    x   = 50; /* window x-offset from top left of screen */
    y   = 10; /* window y-offset from top left of screen */

    window_width = (double) window_width_in_pixels;
    window_height = window_width * (*h / *w);

    pixel_scale = window_width / *w;


    width  = (int) window_width;
    height = (int) window_height;

    window = OpenWindow( display,
                         rootwindow,
                         x, y, width, height,
                         BlackPixel( display, screen),
                         WhitePixel( display, screen ),
                         ExposureMask,
                         visual );

    /* Provide information to the window manager */
    SetStandardHints( display, window, cptr, cptr, x, y, width, height );

    /* Set up Colormap, AFTER creating window, & quit on failure */
    status = SetUpColormap( display, screen, window, visual, &colormap );

    if( status != True )
    {
      fprintf( stderr, "Error: Could not create a Colormap.\n" );
      XCloseDisplay( display );
      exit(1);
     }

    /*  Set up colors in the Colormap */
     black   = AllocNamedColor( display, colormap, 
               "black", BlackPixel( display, screen ) );

     white   = AllocNamedColor( display, colormap,
               "white", WhitePixel( display, screen ) );

     red     = AllocNamedColor( display, colormap,
               "red", black );

     blue    = AllocNamedColor( display, colormap,
               "blue", black );

     green   = AllocNamedColor( display, colormap,
               "green", black );

     magenta = AllocNamedColor( display, colormap,
               "magenta", black );

     orange  = AllocNamedColor( display, colormap,
               "orange", black );

     brown   = AllocNamedColor( display, colormap,
               "brown", black );


     /* Create Graphics Context for Drawing  */
     gc = CreateGC( display, window,
                    black,  /* foreground colour */
                    white );/* background colour */

     /*  Load a font */
     font_struct = LoadFont( display, "fixed", "8x13" );

     /* Set the Graphics Context to draw with this font */
     XSetFont( display, gc, font_struct->fid);

     /* Make Window actually Appear */
     XMapRaised( display, window);
     XFlush( display);


     XNextEvent( display, &event);

     while( event.type != Expose)
      XNextEvent( display, &event);
    

}

/************************************************************************/
/************************************************************************/

void vdu_pen_(
#ifdef ANSI
int ipen
#else
ipen
#endif
)

#ifndef ANSI
int ipen;
#endif

/* for setting current foreground vdu colour */

{
       int icol;

       if( ipen > 7)
       {
       icol = ipen - 8;
       }
       else
       {
       icol = ipen;
       }

       if( icol == 0)
         XSetForeground( display, gc, white);
       else if( icol == 1)
         XSetForeground( display, gc, red);
       else if( icol == 2)
         XSetForeground( display, gc, brown);
       else if( icol == 3)
         XSetForeground( display, gc, blue);
       else if( icol == 4)
         XSetForeground( display, gc, orange);
       else if( icol == 5)
         XSetForeground( display, gc, magenta);
       else if( icol == 6)
         XSetForeground( display, gc, green);
       else
         XSetForeground( display, gc, black);
         
}



/************************************************************************/
/************************************************************************/

void vdu_quit_plot_(
#ifdef ANSI
int wait
#else
wait
#endif
)

#ifndef ANSI
int wait;
#endif


{
    char c[10];

	fflush(stdout);
	if(wait){
#ifdef SUSPEND_PLOT
	  vdu_suspend_plot();
#endif
	  gets(c);
	}

    /*  Close Connection to X Server  */

    XCloseDisplay( display );

}


/************************************************************************/
/************************************************************************/

void vdu_move_pen_(
#ifdef ANSI
double x,
double y
#else
x, y
#endif
)

#ifndef ANSI
double x;
double y;
#endif


/* vdu_move_pen for moving to the point (x,y) metres */

{  /* move */


    x1 = x * pixel_scale;
    y1 = y * pixel_scale;

}


/************************************************************************/
/************************************************************************/

void vdu_draw_line_(
#ifdef ANSI
double x,
double y
#else
x,y
#endif
)

#ifndef ANSI
double x;
double y;
#endif



/* for drawing straight line from current position to point (xp,yp) metres */

{  /* draw */

    int ix1,iy1, ix2,iy2;
    double x2,y2;

    x2  = x * pixel_scale;
    y2  = y * pixel_scale;

    ix1 = (int)x1;
    iy1 = (int)(window_height - y1);

    ix2 = (int)x2;
    iy2 = (int)(window_height - y2);

    XDrawLine( display, window, gc, ix1, iy1, ix2, iy2 );


    /* Send all our Requests to the network, so drawing is visible */
    XFlush( display );

    x1 = x2;
    y1 = y2;
}
  
/************************************************************************/
/************************************************************************/

void vdu_draw_dot_(
#ifdef ANSI
double x,
double y
#else
x,y
#endif
)

#ifndef ANSI
double x;
double y;
#endif


/* for placing a dot at point (x,y) */

{
     vdu_move_pen_(x,y);
     vdu_draw_line_(x,y);
} 
  
/************************************************************************/
/************************************************************************/

void vdu_write_string_(
#ifdef ANSI
char *cptr,
int x,
int y
#else
cptr, x, y
#endif
)

#ifndef ANSI
char *cptr;
int x;
int y;
#endif


/* for writing out a character string starting at column x on row y */

{
       int i, len;
       int x0, y0;
       char *ptr;

       ptr = (char*)calloc(3,1);

       y0=(int)((y-0.5) *window_height/40.0);
       y0=(int)window_height-y0;

       len = strlen(cptr);

       for(i=0;i<len;++i)
       {
		    if (cptr[i] == '\n') continue;

	       ptr[0] = cptr[i]; 

   	    x0=(int)((x-1+i) * window_width/80.0);
			
	       XDrawString( display, window, gc, x0, y0, ptr,1 );
       }

    /* Send all our Requests to the network, so drawing is visible */
       XFlush(display);
}




/************************************************************************/
/************************************************************************/


void vdu_linewidth_(
#ifdef ANSI
double w
#endif
)

#ifndef ANSI
double w;
#endif

{}

/* for setting linewidth for drawing line segments */
/* (dummy function so far)                         */





/************************************************************************/
/************************************************************************/

/*
 *      visual.c
 *      Routine for grabbing a pseudocolor visual 
 */

int SetUpVisual(
#ifdef ANSI
Display *display,
int screen,
Visual **visual,
int *depth
#else
display, screen, visual, depth
#endif
)

#ifndef ANSI
Display *display;
int screen;
Visual **visual;
int *depth;
#endif


/*  SetUpVisual finds a PseudoColor visual on the screen.   */
/*  If possible, it uses the the default visual to avoid    */
/*  technicolor effects on the screen as the mouse is moved */

{
     int          number_visuals;
     XVisualInfo *visual_array;
     XVisualInfo  visual_info_template;
     int          status = False;
     int          screen_class;

#ifdef CPLUSPLUS
     screen_class = DefaultVisual( display, screen )->c_class;
#else
     screen_class = DefaultVisual( display, screen )->class;
#endif

     if( screen_class ==  PseudoColor )
     {
         *visual = DefaultVisual( display, screen );
         *depth  = DefaultDepth( display, screen );
         status = True;
     }
     else
     {
        /* We are looking for a pseudoColor on the current screen */

        /* set Visual structure members, according to compiler type */

#ifdef CPLUSPLUS
        visual_info_template.c_class = PseudoColor;
#else
        visual_info_template.class   = PseudoColor;
#endif
        visual_info_template.screen  = screen;

        visual_array = XGetVisualInfo( display,
              VisualClassMask | VisualScreenMask,
              &visual_info_template,
              &number_visuals );

        /* If successfull, choose the first PseudoColor visual  */
         if( (number_visuals > 0 ) && ( visual_array != NULL ) )
         {
           *visual = visual_array[0].visual;
           *depth  = visual_array[0].depth;
           XFree( (char *)visual_array );
           status = True;
         }
         else
         {
           *visual = CopyFromParent;
           status  = False;
         }
     }

     return( status);

} 






/************************************************************************/
/************************************************************************/

/*
 *      color.c
 *      Color cell routine for X.
 */

unsigned long AllocNamedColor(
#ifdef ANSI
Display *display,
Colormap  colormap,
char colorname[],
unsigned long default_color
#else
display,
colormap,
colorname,
default_color
#endif
)

#ifndef ANSI
Display *display;
Colormap  colormap;
char colorname[];
unsigned long default_color;
#endif

/*
 *      Allocates read-only (sharable) color cell in
 *      the given colormap, using the RGB database to 
 *      convert the color name to an RGB value
 */

{    /* AllocNamedColor  */
     XColor           hardwarecolor, exactcolor;
     unsigned long    color;
     int              status;

     status = XAllocNamedColor( display, colormap,
                       colorname,
                      &hardwarecolor,
                      &exactcolor );

      if( status != 0 )
        {
        color = hardwarecolor.pixel;
        }
      else
        {
        color = default_color;
        }

      return(color);
}



/************************************************************************/
/************************************************************************/

/*
 *      colormap.c
 *      Colormap function for X
 */

int SetUpColormap(
#ifdef ANSI
Display *display,
int screen,
Window window,
Visual *visual,
Colormap *colormap
#else
display,
screen,
window,
visual,
colormap
#endif
)

#ifndef ANSI
Display *display;
int screen;
Window window;
Visual *visual;
Colormap *colormap;
#endif


/*
 *      SetUpColormap creates an X colormap using
 *      the given screen and visual. Uses the default
 *      colormap, if possible, to avoid technicolor
 *      effects on the screen as the mouse is moved.
 */

{
    int status=False;

    if( visual == DefaultVisual( display, screen ) )
      {
       *colormap = DefaultColormap( display, screen );

        status = True;
       }
       else
       {
       /*
        * Create a colormap using the visual
        * found in SetUpVisual
        */

        *colormap = XCreateColormap( display,
                    window,
                    visual,
                    AllocNone );
       /*
        * Check for failure
        */
        if( *colormap != None )
        {
         XSetWindowColormap( display, window,
           *colormap );

         status = True;
         }
         else
         {
         /*
          * At least have a color map anyway!
          */
         *colormap = DefaultColormap( display,
                       screen );
          }
       }
       return( status );
}




/************************************************************************/
/************************************************************************/

/*
 *       loadfont.c
 *       Contains utility function
 *       LoadFont.
 */

XFontStruct *LoadFont(
#ifdef ANSI
Display *display,
char font_name[],
char fallback_font_name[]
#else
display,
font_name,
fallback_font_name
#endif
)

#ifndef ANSI
Display *display;
char font_name[];
char fallback_font_name[];
#endif


/* char     font_name[]           =   name of font to load */
/* char     fallback_font_name[]  =  backup font name */

/*
 *       LoadFont loads in an X font into an XFontStruct
 *       and returns a pointer to that structure. If the
 *       font font_name cannot be loaded, LoadFont
 *       then tries to load in the fallback_font_name font.
 *       If THAT fails, too, then LoadFont will terminate
 *       the program.
 */

{  /* LoadFont */
   XFontStruct  *font_struct;

   font_struct = XLoadQueryFont( display, font_name);

   if ( font_struct == (XFontStruct *) NULL )
         {
         /*
          *   Try to load in
          *   fallback font
          */
          font_struct = XLoadQueryFont( display,
             fallback_font_name );

      if ( font_struct == (XFontStruct *) NULL)
        {
        (void) fprintf( stderr,
           "Error loading fonts [%s] [%s] \n",
            font_name,
            fallback_font_name );
            exit( 1 );
            }
       }
    return( font_struct );

}   /* LoadFont */




/************************************************************************/
/************************************************************************/

/*
 *
 *         fontht.c
 *         Determines height of text in
 *         a given font
 *
 */

int FontHeight(
#ifdef ANSI
XFontStruct *font_struct
#else
font_struct
#endif
)

#ifndef ANSI
XFontStruct *font_struct;
#endif


{        /* FontHeight */
         int height;

         height = font_struct->ascent +
                  font_struct->descent;

         return( height );

}  /* FontHeight */





/************************************************************************/
/************************************************************************/

/*
 *     classhnt.c
 *
 *     Code for sending class hints to
 *     the window manager
 *
 */

void SetClassHints(
#ifdef ANSI
Display *display,
Window window,
char *res_name,
char *res_class
#else
display,
window,
res_name,
res_class
#endif
)

#ifndef ANSI
Display *display;
Window window;
char *res_name;
char *res_class;
#endif


/*
 *      Sets the class hints (the WM_CLASS property)
 *      on the given window. res_name is usually
 *      argv[0] (the program's name) and res_class
 *      usually starts with an upper-case letter.
 */

{   /* SetClassHints */
    XClassHint class_hints;

    class_hints.res_class = res_class;
    class_hints.res_name  = res_name;

    XSetClassHint( display, window, &class_hints );

}   /* SetClassHints */




/************************************************************************/
/************************************************************************/


Display *ConnectToServer(
#ifdef ANSI
char display_name[],
int *screen,
Window *rootwindow
#else
display_name,
screen,
rootwindow
#endif
)

#ifndef ANSI
char display_name[];
int *screen;
Window *rootwindow;
#endif


{
    Display  *display;

    display = XOpenDisplay( display_name );

    if( display == (Display *) NULL )
      {
       (void) fprintf( stderr,
          "Cannot connect to X server [%s]\n",
           XDisplayName( display_name ) );

        exit( 1 );

       }

     *screen = DefaultScreen( display );

     *rootwindow = RootWindow( display, *screen );

     return( display );
}






/************************************************************************/
/************************************************************************/

GC CreateGC(
#ifdef ANSI
Display *display,
Drawable  drawable,
unsigned long forecolor,
unsigned long  backcolor
#else
display,
drawable,
forecolor,
backcolor
#endif
)

#ifndef ANSI
Display *display;
Drawable  drawable;
unsigned long forecolor;
unsigned long  backcolor;
#endif


/*
 *    Creates a graphics context with the given
 *    foreground and background pixel values (colours)
 */

{
    XGCValues   xgcvalues;
    GC          gc;

    xgcvalues.foreground = forecolor;
    xgcvalues.background = backcolor;

    gc = XCreateGC( display,
                    drawable,
                    ( GCForeground | GCBackground ),
                    &xgcvalues );

    return( gc );
}





/************************************************************************/
/************************************************************************/

/*
 *     sizehint.c
 *
 *     Code for sending size hints to
 *     the window manager
 *
 */


void SetSizeHints(
#ifdef ANSI
Display *display,
Window window,
int x,
int y,
int width,
int height
#else
display,
window,
x,
y,
width,
height
#endif
)

#ifndef ANSI
Display *display;
Window window;
int x;
int y;
int width;
int height;
#endif



{   /* SetSizeHints */
    XSizeHints sizehints;

    /*
     *  Get hint values
     */
    FillSizeHints( x, y, width, height, &sizehints );


    /*
     * XSetWMNormalHints is new in R4.
     * It replaces the old R3 XsetNormalHints routine
     */

     XSetWMNormalHints( display,
                        window,
                        &sizehints );
}






/************************************************************************/
/************************************************************************/

void FillSizeHints(
#ifdef ANSI
int x,
int y,
int width,
int height,
XSizeHints *sizehints
#else
x,
y,
width,
height,
sizehints
#endif
)

#ifndef ANSI
int x;
int y;
int width;
int height;
XSizeHints *sizehints;
#endif


/*
 *     Fills in an XSizeHints structure. Note that we
 *     lie and say that the user picked the size and
 *     location (USPosition and USSize). We could use
 *     PPosition and PSize, but it is easier to place
 *     your window where you want.
 */

{  /* FillSizeHints */

   /*
    *  Set size hints
    */

    sizehints->x = x;
    sizehints->y = y;
    sizehints->height = height;
    sizehints->width = width;
    sizehints->min_height = height;
    sizehints->min_width = width;
    sizehints->flags = USPosition | USSize |PMinSize;
    sizehints->base_width = width;
    sizehints->base_height = height;
    sizehints->flags |= PBaseSize;
} 




/************************************************************************/
/************************************************************************/

/*
 *     window.c
 *
 *     Code for creating a window 
 *
 */


/*
 *    All our windows have a 2-pixel wide border
 *    (which window managers like mwm and twm may override).
 *    This can be changed or the border_width can be passed
 *    as a parameter.
 */

#define     BORDER_WIDTH   2

/*
 *    Define application class
 */
#define     APPL_CLASS     "Examples"


Window OpenWindow(
#ifdef ANSI
Display *display,
Window parent,
int x,
int y,
int width,
int height,
unsigned long bordercolor,
unsigned long backcolor,
unsigned long event_mask,
Visual *visual
#else
display,
parent,
x,
y,
width,
height,
bordercolor,
backcolor,
event_mask,
visual
#endif
)

#ifndef ANSI
Display *display;
Window parent;
int x;
int y;
int width;
int height;
unsigned long bordercolor;
unsigned long backcolor;
unsigned long event_mask;
Visual *visual;
#endif


/* Display       *display;         X server connection */

/* Window         parent;          parent window */
/* int            x, y;            location */
/* int            width, height;   size */
/* unsigned long  bordercolor;     window's border color */
/* unsigned long  backcolor;       window's background color */
/* unsigned long  event_mask;      Just Expose will do */
/* Visual        *visual;          Normally CopyFromParent */

{  /* OpenWindow */
    Window               window;
    XSetWindowAttributes attributes;
    unsigned long        attr_mask;

    /*
     *  Set up window attributes before creating window.
     *  Don't confuse CWBackPixel with CWBackingPixel ! 
     */
     attributes.event_mask = event_mask;   
     attributes.border_pixel = bordercolor;   
     attributes.background_pixel = backcolor;   
     attr_mask = CWEventMask | CWBackPixel | CWBorderPixel;

    /*
     *  Override-Redirect windows make an end-run
     *  around a window manager.
     *  Try next 2 lines commented out and then compiled in
     *  Well behaved X applications only use override-redirect
     *  windows for pop-up menus.
     */

     /*
      attributes.override_redirect = True;
      atr_mask                    |= CWOverrideRedirect;
      */

      /*
       * Create the window
       */
      window = XCreateWindow( display, parent, x, y, width, height,
                              BORDER_WIDTH,
                              CopyFromParent,     /* depth */
                              InputOutput,        /* class */ 
                              visual,
                              attr_mask,
                              &attributes );

                  return( window );
    }








/************************************************************************/
/************************************************************************/

void SetStandardHints(
#ifdef ANSI
Display *display,
Window window,
char app_name[],
char wind_name[],
int x,
int y,
int width,
int height
#else
display,
window,
app_name[],
wind_name[],
x,
y,
width,
height
#endif
)

#ifndef ANSI
Display *display;
Window window;
char app_name[];
char wind_name[];
int x;
int y;
int width;
int height;
#endif


/* char        app_name[];    application name */
/* char        wind_name[];   window name      */

/*
 *    Convenience wrapper function to call utility
 *    functions and set up the minimum necessary
 *    hints for the window manager.
 */

{
    SetSizeHints( display, window, x, y, width, height );

    SetWindowName( display, window, wind_name );

    SetClassHints( display, window,
         app_name,           /* res_name */
         APPL_CLASS );       /* res_class */

    SetWMHints( display, window,
                NormalState );
}







/************************************************************************/
/************************************************************************/

/*
 *    wmname.c
 *    Code for setting a window name.
 */


void SetWindowName(
#ifdef ANSI
Display *display,
Window window,
char  name[]
#else
display,
window,
name
#endif
)

#ifndef ANSI
Display *display;
Window window;
char  name[];
#endif


{ /* SetWindowName */
  /*
   *  Give the window a name in case the window
   *  manager provides title bars. We use the
   *  old R3 method here, to avoid the complexities
   *  of the XTextProperty structures, which were introduced
   *  in X11 Release 4.
   */
   XStoreName( display, window, name );
}





/************************************************************************/
/************************************************************************/

/*
 *     wmhints.c
 *
 *     Code for sending window hints to
 *     the window manager
 *
 */


void SetWMHints(
#ifdef ANSI
Display *display,
Window window,
int initial_state
#else
display,
window,
initial_state
#endif
)

#ifndef ANSI
Display *display;
Window window;
int initial_state;
#endif

/*
 *      Sets the window manager or "WM" hints. 
 *      The initial_state can be one of:
 *
 *      WithdrawnState (0)
 *      NormalState    (1)
 *      IconicState    (3)
 *
 */

{   /* SetWMHints */
    XWMHints wm_hints;

    /*
     * The flag field sp[ecifies which
     * part of the structure are filled in
     */

     wm_hints.flags                  = InputHint  |  StateHint;

    /*
     *  This tells the window manager 
     *  whether we want the window to
     *  start out in the ionic or normal state
     */

     wm_hints.initial_state   =  initial_state;

    /*
     *  This tells the window manager
     *  our application would like to
     *  receive keyboard input, if the
     *  application asks for keyboard input
     */

     wm_hints.input           = True;


     XSetWMHints( display, window, &wm_hints );
}





