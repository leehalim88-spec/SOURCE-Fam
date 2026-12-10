/***************************************************************/
/*      Graphics subroutines written in C for interfacing      */
/*      MEBS device independent graphics subroutines with      */
/*     a device driven by Encapsulated PostScipt               */
/*                                                             */
/*           Copyright (C) by MEBS, December  1995             */
/***************************************************************/

/* set include files  */

#include "plot.h"

struct eps_data eps={0,"",0.,0.,0,0,0,{0,1,1,1,1,1,1,2,1,1,1,1,1,1,1,1,1}};

/************************************************************************/
/***************************** EPS ROUTINES *****************************/
/************************************************************************/

/************************************************************************/
/************************************************************************/

void eps_setup_(double *paper_width, double *paper_height)

/* for setting the plotter */

{
	char filename[120];
	char response, string[10];
	int key, file_error;

	eps.w = *paper_width;
	eps.h = *paper_height;
	eps.down = 0;

    /* check if the PostScript output is to be in colour */

  printf("\nDo you require the PostScript output to be in colour? (y/n)\n");

  do
  {
	do{
		gets(string);
		response = string[0];
		key = tolower((int)response);
	}while( key != 'y' && key != 'n');
	if (key == 'y') eps.colour = 1;
	if (key == 'n') eps.colour = 0;
  }
  while (key != 'n'  &&  key != 'y');

	/* loop over this section until a valid file name has been entered */

	do{

		file_error = 0;

      /* get root filename for EPS commands */

		printf("\n\nEnter ROOT filename for EPS commands\n");
	   do{
			gets(filename);
		}while(filename[0] == 0);

      /* add filename extension ".eps" */

    strcat( filename, ".eps");

	/* check if file exists - if it does, check it is OK to overwrite it */

		eps.fp = fopen(filename,"r");
		if(eps.fp != (FILE *)0){
			printf("\nThe given file already exists. Is it O.K. to overwrite it (y/n)?\n");
			do{
				gets(string);
				response = string[0];
				key = toupper((int)response);
			}while( key != 89 && key != 78);
			if( key == 78)	file_error = 1;
			fclose(eps.fp);
		}

		if(!file_error){
			eps.fp = fopen(filename,"w");
			if(eps.fp == (FILE *)0){
				printf("\nAn error occurred when opening the file. Please choose another name.\n\n");
				file_error = 1;
				fclose(eps.fp);
			}
		}
	}while(file_error);

	strcpy(filename, eps.filename);

	/* print the initialisation characters to the output file */

	fprintf(eps.fp,"%%!PS-Adobe-3.0 EPSF-3.0\n");
	fprintf(eps.fp,"%%%%BoundingBox: %7.1lf %7.1lf %7.1lf %7.1lf\n",
						 0.0, 0.0, 
						 *paper_width * 2834.64, *paper_height * 2834.64);
	fprintf(eps.fp,"%%%%Creator: MEBS Plot routines\n");
	fprintf(eps.fp,"%%%%Title: MEBS EPS Plot\n");
	fprintf(eps.fp,"%%%%EndComments\n");
	fprintf(eps.fp,"/Courier findfont 14.236 scalefont setfont\n");
	fprintf(eps.fp,"     549.0 33.0 translate\n");
	fprintf(eps.fp,"           90.0 rotate\n");
	eps.ipold = 0;

}

/************************************************************************/
/************************************************************************/

void eps_pen_(int i)

/* for setting pen colour for colour PostScript output, using RGB index */
/* (only activated if eps.colour == 1)                                  */

{

  /* if new and old pen colours are the same, return */
  if (i == eps.ipold) return;

  /* if colour output is required */
  if (eps.colour)
  {
    switch (i)
    {
      case 1:   fprintf(eps.fp, "  0.0  0.0  1.0"); break;  /* blue    */
      case 2:   fprintf(eps.fp, "  0.0  1.0  0.0"); break;  /* green   */
      case 3:   fprintf(eps.fp, "  0.0  1.0  1.0"); break;  /* cyan    */
      case 4:   fprintf(eps.fp, "  1.0  0.0  0.0"); break;  /* red     */
      case 5:   fprintf(eps.fp, "  1.0  0.0  1.0"); break;  /* magenta */
      case 6:   fprintf(eps.fp, "  0.0  1.0  1.0"); break;  /* yellow  */
      case 7:   fprintf(eps.fp, "  0.0  0.0  0.0"); break;  /* black   */
      case 8:   fprintf(eps.fp, "  1.0  1.0  1.0"); break;  /* white   */

      case 9:   fprintf(eps.fp, "  0.0  0.0  1.0"); break;  /* blue    */
      case 10:  fprintf(eps.fp, "  0.0  1.0  0.0"); break;  /* green   */
      case 11:  fprintf(eps.fp, "  0.0  1.0  1.0"); break;  /* cyan    */
      case 12:  fprintf(eps.fp, "  1.0  0.0  0.0"); break;  /* red     */
      case 13:  fprintf(eps.fp, "  1.0  0.0  1.0"); break;  /* magenta */
      case 14:  fprintf(eps.fp, "  0.0  1.0  1.0"); break;  /* yellow  */
      case 15:  fprintf(eps.fp, "  0.0  0.0  0.0"); break;  /* black   */
      case 16:  fprintf(eps.fp, "  1.0  1.0  1.0"); break;  /* white   */

      default:  fprintf(eps.fp, "  0.0  0.0  0.0"); break;  /* black   */
    }
    fprintf(eps.fp, " setrgbcolor\n");
  }
  else
  { /* if black and white pens, change pen width */
    fprintf(eps.fp,"%d setlinewidth\n",eps.icolp[i]);
  }

	eps.ipold = i;

}

/************************************************************************/
/************************************************************************/


void eps_linewidth_( double w)

/* for setting the linewidth for drawing line segments */

{
  fprintf(eps.fp, "%15.1f setlinewidth\n", w);
}

/************************************************************************/
/************************************************************************/

void eps_move_pen_(double xp, double yp)

/* for moving to the point (xp,yp) metres */

{
	double x,y;

	x = 2834.64 *  xp;
	y = 2834.64 *  yp;
	
	fprintf(eps.fp,"%7.1lf %7.1lf moveto\n", x, y); 
}

/************************************************************************/
/************************************************************************/

void eps_draw_line_(double xp, double yp)

/* for drawing straight line from current position to point (xp,yp) metres */

{
	double x,y;

	x = 2834.64 *  xp;
	y = 2834.64 *  yp;
	
	fprintf(eps.fp,"%7.1lf %7.1lf lineto stroke %7.1lf %7.1lf moveto \n", x, y, x, y); 
}

/************************************************************************/
/************************************************************************/

void eps_draw_dot_(double xp, double yp)

/* for plotting a dot at (xp,yp) metres */

{
	double x,y;

	x = 2834.64 *  xp;
	y = 2834.64 *  yp;
	
	fprintf(eps.fp,"%7.1lf %7.1lf moveto \n", x, y); 
	fprintf(eps.fp,"%7.1lf %7.1lf lineto \n", x, y); 
}

/************************************************************************/
/************************************************************************/

void eps_write_string_(char *cptr, int ix, int iy)

/* for writing out a string of characters	starting at column ix on row iy */

{
	int i;
	double xp,yp;

	xp = (double)(ix-1)*eps.w/80.;
	yp = (double)(iy-1)*eps.h/40.;

	eps_move_pen_(xp,yp);
	fprintf(eps.fp,"(%s) show\n", cptr);
}

/************************************************************************/
/************************************************************************/

void eps_quit_plot_()

/* for parking plotter pen and closing files */

{
	fprintf(eps.fp,"stroke showpage\n");
	fclose(eps.fp);
}



