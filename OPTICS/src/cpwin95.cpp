/***************************************************************/
/*                 Windows 95 graphics driver                  */
/*         for interfacing MEBS plotting programs              */
/*                                                             */
/*           Copyright (C) by MEBS, October 2000               */
/***************************************************************/

/* set include files */

#include "plot.h"
#include <process.h>


void vdu_raise_pen(void);
void vdu_lower_pen(void);


struct win95_data vdu=
 { 
   (FILE *)0,   /* no file for plotter commands */
       0.,0.,       /* zero width, height */
           0,           /* pen up initially */
           0,           /* no previous pen */
     0,0,0,0,             /* zero counts of commands, coordinates, pens & texts */
   5000, 1000, 100, 100,  /* array sizes of commands, coordinates, pens & texts */
	0, 0, 0, 0, 0,         /* null pointers to array starts */
   {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16}, /* pen numbers */
   "c:\\viewer.exe",  /* where to find viewer */
   "c:\\win95.mvw",   /* where to find output file */
   " "                /* where to find info on MEBS s/w */
};


/************************************************************************/
/***************************** VDU ROUTINES *****************************/
/************************************************************************/


/************************************************************************/
/************************************************************************/

void vdusize_(double *width, double *height)

/* for defining the width and height of the graphics screen (in metres) */

{
	*width  = 0.221;
	*height = 0.153;
}

/************************************************************************/
/************************************************************************/

void vdu_setup_(double *paper_width, double *paper_height)

/* for setting the graphics mode on the vdu */

{
   FILE *info_file;
	int found, file_error;
   int use_info_file=0;
   char path[501];
   char line[201];
  
 	vdu.w = *paper_width;
	vdu.h = *paper_height;
	vdu.down = 0;

   /* set default viewer executable and plot file */
   strcpy(vdu.viewer_path, "c:\\viewer.exe");
   strcpy(vdu.mvw_path,    "c:\\win95.mvw");


   /* look for info file on path */
//   path = searchpath("mebsinfo.txt");
     _searchenv( "mebsinfo.txt", "PATH", path);

   /* if info file exists, try to open it */
   if(*path != '\0' )
   {
     strcpy(vdu.info_path, path);
     info_file = fopen(vdu.info_path, "r");
     if(info_file != (FILE *)0) use_info_file = 1;
   }

   /* if info file opened, copy any relevant path info from it */
   if(use_info_file)
   {
      found = vdu_find_line(info_file,"Viewer Executable Directory", line);
      if(found)
      {
        fgets(vdu.viewer_path, 200, info_file);
        vdu_remove_trailing_spaces(vdu.viewer_path);
        strcat(vdu.viewer_path, "\\viewer.exe");
      }

      found = vdu_find_line(info_file,"Viewer Graphics File Directory", line);
      if(found)
      {
        fgets(vdu.mvw_path, 200, info_file);
        vdu_remove_trailing_spaces(vdu.mvw_path);
        strcat(vdu.mvw_path, "\\win95.mvw");
      }

     fclose(info_file);
   }

	/* loop over this section until a valid file name has been entered */
	do
   {
      file_error = 0;
		vdu.fp = fopen(vdu.mvw_path,"wb");

		if(vdu.fp == (FILE *)0)
      {
			printf("\nAn error occurred when opening the grpahics file. \n"
                "Please choose another file name.\n\n");
         gets(vdu.mvw_path);
			file_error = 1;
			fclose(vdu.fp);
		}
	}while(file_error);	

	vdu.ipold = 0;

}

/************************************************************************/
/************************************************************************/

void vdu_pen_(int i)

/* for choosing a new plotter pen colour */

{
	char command = 'P';

	if (i != vdu.ipold){ /* if new pen is not the same as existing pen */
		fwrite(&command, 1, 1, vdu.fp);
		fwrite(vdu.icolp+i, sizeof(int), 1, vdu.fp);
		vdu.ipold = i;
	}
}

/************************************************************************/
/************************************************************************/

void vdu_raise_pen()

/* for raising plotter pen */
{
	char command = 'U';
	fwrite(&command, 1, 1, vdu.fp);
}


/************************************************************************/
/************************************************************************/

void vdu_lower_pen()

/* for lowering plotter pen */
{
	char command = 'D';
	fwrite(&command, 1, 1, vdu.fp);
}

/************************************************************************/
/************************************************************************/

void vdu_plot_no_clip(double xp, double yp)

/* for moving the pen to point (xp,yp) metres, ignoring window edges */

{
	char command = 'M';
	double x,y;

	/* convert to units of 0.1mm */

	x = 10000.0 * xp;
	y = 10000.0 * yp;

	fwrite(&command, 1, 1, vdu.fp);
	fwrite(&x, sizeof(x), 1, vdu.fp);
	fwrite(&y, sizeof(y), 1, vdu.fp);


}


/************************************************************************/
/************************************************************************/


void vdu_linewidth_(double w)
/* for setting linewidth for drawing line segments */

/* BETA function so far */

{
  char command = 'T';
  fwrite(&command, 1, 1, vdu.fp);
  fwrite(&w , sizeof(double), 1, vdu.fp);

}



/************************************************************************/
/************************************************************************/

void vdu_move_pen_(double xp, double yp)

/* for moving to the point (xp,yp) metres */

{
	if (vdu.down){
		vdu.down = 0;
		vdu_raise_pen();
	}

	vdu_plot_no_clip(xp, yp);
}

/************************************************************************/
/************************************************************************/

void vdu_draw_line_(double xp, double yp)

/* for drawing straight line from current position to point (xp,yp) metres */

{
	if (!vdu.down)	{
		vdu.down = 1;
		vdu_lower_pen();
	}

	vdu_plot_no_clip(xp, yp);
}

/************************************************************************/
/************************************************************************/

void vdu_draw_dot_(double xp, double yp)

/* for plotting a dot at (xp,yp) metres */

{
	char command = 'M';
	double x,y;

	x = 10000.0 * xp + .25;
	y = 10000.0 * yp + .25;

	vdu_move_pen_(xp,yp);
	vdu_lower_pen();
	fwrite(&command, 1, 1, vdu.fp);
	fwrite(&x, sizeof(x), 1, vdu.fp);
	fwrite(&y, sizeof(y), 1, vdu.fp);
	vdu_raise_pen();
}

/************************************************************************/
/************************************************************************/

void vdu_write_string_(char *cptr, int ix, int iy)

/* for writing out a string of characters	starting at column ix on row iy */

{
	char command = 'W';
	double xp,yp;
        int len;

	xp = (double)(ix-1) *vdu.w/80.;
	yp = (double)(iy  ) *vdu.h/40.;

        len = strlen(cptr)+1;

	vdu_move_pen_(xp,yp);

	fwrite(&command, 1, 1, vdu.fp);
	fwrite(cptr, 1, len, vdu.fp);


}


/************************************************************************/
/************************************************************************/

void vdu_write_string_pixel_(char *cptr, double xp, double yp)

// for writing out a string of characters starting at pixel xp, yp

{
	char command = 'W';

        int len = strlen(cptr)+1;

	vdu_move_pen_(xp,yp);

	fwrite(&command, 1, 1, vdu.fp);
	fwrite(cptr, 1, len, vdu.fp);


}

/************************************************************************/
/************************************************************************/

void vdu_quit_plot_(int wait)

/* for parking plotter pen and closing files */

{
   char command = 'Q';
   char graphics_file[301];
   int mode = P_WAIT;
   int len = strlen(vdu.mvw_path);

	vdu_raise_pen();
	fwrite(&command, 1, 1, vdu.fp);
	fclose(vdu.fp);

        vdu.fp = NULL;

   strncpy(graphics_file, vdu.mvw_path, len);
   graphics_file[len+1] = 0;


   /* if interactive, dont wait for viewer to finish */
   /* and show plot in window at corner of screen    */
   if(wait == -1)
   {
      strcat(graphics_file, "show");
	  mode = P_NOWAIT;
   }

   /* execute viewer program to display plot */
//	spawnl(mode, vdu.viewer_path, vdu.mvw_path, vdu.mvw_path, NULL);
        spawnl(mode, "C:\\viewer.exe", "c:\\win95.mvw", "c:\\win95.mvw", NULL);
//        spawnl(mode, "c:\\viewer.exe", NULL, NULL, NULL);

}

/************************************************************************/
/************************************************************************/

void vdu_set_font_(int size, char* name)
{
	char command = 'F';

        int len = strlen(name)+1;

	double dsize = (double)(size);
        double dlen  = (double)(len);

	fwrite(&command, 1, 1, vdu.fp);
	fwrite(&dsize, sizeof(dsize), 1, vdu.fp);
	fwrite(&dlen,  sizeof(dlen),  1, vdu.fp);
	fwrite(name, 1, len, vdu.fp);
}


/**********************************************************************/
/**********************************************************************/

int vdu_find_line(FILE *file, char *key_word, char *line)

/* searches given plot file for line beginning with given key-word */
/* search is started from the first line of the plot file          */
/* key-word is converted to upper case before search               */
/* the line number of the keyword is returned, if found            */
/* else zero is returned                                           */

{
  int i, found=0, line_number, length;
  char uc_key_word[201];

  rewind(file);

  length = strlen(key_word);

  if(length > 200) return 0;

  /* convert key word to upper case */
  for(i=0; i<length; ++i) uc_key_word[i] = (char)toupper( (int)key_word[i]);

  line_number = 0;

  do
  {
	/* get next line of file, and break if end-of-file */
	if(fgets(line, 200, file) == NULL) break;

	++line_number;

    /* convert line to upper case */
	for(i=0; i<length; ++i) line[i] = (char)toupper( (int)line[i]);

    /* if keyword and line compare, set found flag */
	if(!strncmp(uc_key_word,line,length)) found = 1;

  }while(!found);

  if(found)
    return(line_number);
  else
    return(0);

}

/**********************************************************************/
/**********************************************************************/

void vdu_remove_trailing_spaces(char *string)

/*  for removing trailing spaces, carriage returns and tabs from a string  */

{
  char *p = string;

  /* find end of string */
  while(*p) ++p;
  --p;

  /* go back to last non-white space */
  while(isspace(*p)) --p;

  /* terminate string after last non-white space */
  *(p+1) = 0;
}


