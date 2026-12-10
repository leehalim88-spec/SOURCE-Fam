/***************************************************************/
/*      Graphics subroutines written in C for interfacing      */
/*      MEBS device independent graphics subroutines with      */
/*     a device driven by Hewlett-Packard Graphics Language    */
/*                                                             */
/*           Copyright (C) by MEBS, February  1994             */
/***************************************************************/

/* set include files  */

#include "plot.h"

struct hpgl_data hpg={0,"",0.,0.,0,0,{0,5,3,7,2,6,4,1,8,5,3,7,2,6,4,1,8}};

/************************************************************************/
/***************************** HPGL ROUTINES ****************************/
/************************************************************************/



/************************************************************************/
/************************************************************************/

void hpg_setup_(double *paper_width, double *paper_height)

/* for setting the plotter */

{
	char filename[50];
	char response, string[10];
	int key, file_error;

	hpg.w = *paper_width;
	hpg.h = *paper_height;
	hpg.down = 0;

	/* loop over this section until a valid file name has been entered */

	do{

		file_error = 0;

	/* get name of file for HP-GL commands */

		printf("\n\nEnter ROOT filename for HP-GL plotter commands\n");
	   do{
			gets(filename);
		}while(filename[0] == 0);

      /* add filename extension ".hgl" */

    strcat( filename, ".hgl");

	/* check if file exists - if it does, check it is OK to overwrite it */

		hpg.fp = fopen(filename,"r");
		if(hpg.fp != (FILE *)0){
			printf("\nThe given file already exists. Is it O.K. to overwrite it (y/n)?\n");
			do{
				gets(string);
				response = string[0];
				key = toupper((int)response);
			}while( key != 89 && key != 78);
			if( key == 78)	file_error = 1;
			fclose(hpg.fp);
		}

		if(!file_error){
			hpg.fp = fopen(filename,"w");
			if(hpg.fp == (FILE *)0){
				printf("\nAn error occurred when opening the file. Please choose another name.\n\n");
				file_error = 1;
				fclose(hpg.fp);
			}
		}
	}while(file_error);	

	strcpy(filename, hpg.filename);

	/* print the initialisation characters to the output file */

	fprintf(hpg.fp,"IN;SP0;\n");
	fprintf(hpg.fp,"PU;\nPA 250,7479;\n");
	hpg.ipold = 0;

}

/************************************************************************/
/************************************************************************/

void hpg_pen_(int i)

/* for choosing a new plotter pen */

{
   /* change pen, if new pen is not the same as existing pen */
	if (i != hpg.ipold)
   { 
      fprintf(hpg.fp,"SP%1d;\n",hpg.icolp[i]);
      /* select pen thickness */
      if(i > 8) 
        fprintf(hpg.fp,"PT 1.0\n");
      else
        fprintf(hpg.fp,"PT 0.5\n");
		hpg.ipold = i;
	}
}

/************************************************************************/
/************************************************************************/

void hpg_linewidth_( double w)
/* for setting linewidth for drawing line segments */
{

/* function not debugged - sort out later */
	fprintf(hpg.fp,"PT %f;\n", w);

}



/************************************************************************/
/************************************************************************/

void hpg_raise_pen()

/* for raising plotter pen */
{
	fprintf(hpg.fp,"PU;\n");
}


/************************************************************************/
/************************************************************************/

void hpg_lower_pen()

/* for lowering plotter pen */
{
	fprintf(hpg.fp,"PD;\n");
}

/************************************************************************/
/************************************************************************/

void hpg_plot_no_clip(double xp, double yp)

/* for moving the pen to point (xp,yp) metres, ignoring window edges */

{
	int ix,iy;

	ix = (int)(40000.0 * xp) + 250;
	iy = (int)(40000.0 * yp) + 279;
	fprintf(hpg.fp,"PA%6d,%6d;\n",ix,iy);
}


/************************************************************************/
/************************************************************************/

void hpg_move_pen_(double xp, double yp)

/* for moving to the point (xp,yp) metres */

{
	if (hpg.down){
		hpg.down = 0;
		hpg_raise_pen();
	}

	hpg_plot_no_clip(xp, yp);
}

/************************************************************************/
/************************************************************************/

void hpg_draw_line_(double xp, double yp)

/* for drawing straight line from current position to point (xp,yp) metres */

{
	if (!hpg.down)	{
		hpg.down = 1;
		hpg_lower_pen();
	}

	hpg_plot_no_clip(xp, yp);
}

/************************************************************************/
/************************************************************************/

void hpg_draw_dot_(double xp, double yp)

/* for plotting a dot at (xp,yp) metres */

{
	int ix,iy;

	ix = (int)(40000.0 * xp) + 250 + 1;
	iy = (int)(40000.0 * yp) + 279 + 1;

	hpg_move_pen_(xp,yp);
	hpg_lower_pen();
	fprintf(hpg.fp,"PA%6d,%6d;\n",ix,iy);
	hpg_raise_pen();
}

/************************************************************************/
/************************************************************************/

void hpg_write_string_(char *cptr, int ix, int iy)

/* for writing out a string of characters	starting at column ix on row iy */

{
	int i;
	double xp,yp;

	xp = (double)(ix-1)*hpg.w/80.;
	yp = (double)(iy-1)*hpg.h/40.;

	hpg_move_pen_(xp, yp);
	fprintf(hpg.fp,"SR 0.8,1.5136;\nLB%s%c\n", cptr, 3);

}

/************************************************************************/
/************************************************************************/

void hpg_quit_plot_()

/* for parking plotter pen and closing files */

{
	fprintf(hpg.fp,"SP0;PU;PA 250,7479;\n");
	fclose(hpg.fp);
}



