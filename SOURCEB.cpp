/*
         *******************************************************
         *                                                     *
         *                       SOURCE                        *
         *                                                     *
         *                     Version 1.5                     *
         *                                                     *
         * For Analyzing and Designing Electron or Ion Sources *
         *                                                     *
         *  Copyright (c) Munro's Electron Beam Software Ltd   *
         *                                                     *
         *                    February 1999                    *
         *                                                     *
         *******************************************************


                              Program SOURCEB

              for computing and plotting the brightness function
                           versus beam half angles

   The main parameters are defined as follows:

   NMAX  = maximum permitted number of trajectories
   MMAX  = number of intervals + 1
*/


/**********************************************************************/
/**********************************************************************/


                    /*  preprocessor directives  */


/*  include files  */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "plot.h"


/*  global parameters  */

#define NMAX  4001
#define MMAX  2001



/**********************************************************************/
/**********************************************************************/


     /*  function prototypes, global structures & file pointers  */


/*  function prototypes  */

void display_heading(void);
void open_data_files(int chac, char *argv[]);
FILE *open_one_file(char *root, char *extension, char *mode);
void set_keywords (void);
void check_spelling_of_keywords (void);
void reset_ctest (char ctest[], char ctest0[], int k);
int  check_keywords (char ctest[], int it);
void allocate_memory(void);
double *new_double_vector( int nl, int nh);
void delete_double_vector( double *p, int nl);
void read_title(void);
int  read_line(FILE *unit, double value[]);
void error_message(char s[]);
void read_rotational_symmetry(void);
void read_planar_symmetry(void);
void read_liquid_metal_ion_emission(void);
void read_cathode_temperature(void);
void read_energy_spread(void);
int  find_line(FILE *fp, char key_word[41], char line[], int *it);
void read_source_parameters(void);
void least_fit_polynomial(double z[], double s[], double a[], int l, int n);
void solve_full_matrix_equation(double a[], double b[], int ll);
void compute_and_plot_brightness(void);
void compute_current_contained(void);
void compute_brightness_table(void);
void interpolate_using_cubic_spline(double xi[], double yi[], int ni,
     double x[], double y[], int n);
void calculate_cubic_spline_coefficients(double x[], double y[], int n,
     double s[], double t[], double u[]);
double set_diameter_of_spherical_disc(double slope);
void plot_brightness_funtion(void);
void read_plot_data(void);
void interpolate_brightness_distribution(void);
void find_maximum_values (double *zmax, double z[]);
void initialise_graphics(void);
void plot_box(double xmin, double xmax, double ymin, double ymax);
void plot_line(double x[], double y[], int n1, int n2);
void plot_brightness_curve(void);
void plot_axis(double x1, double x2, double y, double dy, int intx, int k);
void write_title(void);
int  read_key(int old_value);
int  getline(char *line, int max);
double get_double(double old_value);
int  get_int(int old_value);


/*  global structures  */

struct title_data
{
  char title[133], keywords[48][26];
}
title;

struct source_parameters
{
  double va, tc, dv, dcr, zcr, cs3, cs5, cc0, cc1, csa;
  double *zc, *rc, *cj, *zx, *sx, *slg, *slx, *cisa, *alpha;
  int    lt0;
  int    sym;
  char   lmis, units, root[31];
}
param;

struct table_values
{
  double alref;
  double *alpha, *cisa, *beta;
  double *alphai, *betai;
  int    lt;
}
table;

struct plot_parameters
{
  double width, height;
  double zcen, rcen, zscale, rscale, zmin, zmax, rmin, rmax;
  double xmin, xmax, ymin, ymax;
  int    intz, intr, igt, ihp, ips;
}
plot;

struct plot_boundary_parameters
{
  double ya, yb;
}
boun;


/*  file pointers  */

FILE *dat_file;
FILE *par_file;
FILE *opt_file;
FILE *bri_file;


/*********************************************************************/
/*********************************************************************/


                        /*  main program  */


int main (int argc, char *argv[])

{
  display_heading();

  open_data_files(argc, argv);

  set_keywords ();

  check_spelling_of_keywords ();

  allocate_memory();

  read_title();

  read_source_parameters();

  compute_and_plot_brightness();

  return(0);

}


/*********************************************************************/
/*********************************************************************/


/*  display_heading for writing program title on terminal  */


void display_heading(void)

{
  printf("\n\n");

  printf("     ******************************************************************\n");
  printf("     *                                                                *\n");
  printf("     *                          SOURCE V1.5                           *\n");
  printf("     *                                                                *\n");
  printf("     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf("     *                                                                *\n");
  printf("     * Copyright (C) Munro's Electron Beam Software Ltd February 1999 *\n");
  printf("     *                                                                *\n");
  printf("     ******************************************************************\n");

  printf("\n\n");

  printf("      Program SOURCEB  For Computing and Plotting Brightness Function\n");
  printf("      ---------------  ----------------------------------------------\n");
  printf("                       versus Beam Half Angles\n");
  printf("                       -----------------------\n");

  printf("\n\n");
}


/**********************************************************************/
/**********************************************************************/


/*  open_data_files for opening data files  */


void open_data_files(int argc, char *argv[])

{
  char root[31];

  if (argc > 1)
    strcpy (param.root, argv[1]);
  else
  {
    printf ("\nEnter Electron Source (or Lens) Root Filename:   ");
    gets(param.root);
  }

  printf("\nOpening files:\n");

  dat_file = open_one_file (param.root, "dat", "r");
  par_file = open_one_file (param.root, "par", "r");
  opt_file = open_one_file (param.root, "opt", "r");
  bri_file = open_one_file (param.root, "bri", "w");

  /* set the default name of title as root filename */

  strcpy (title.title, param.root);

}


/**********************************************************************/
/**********************************************************************/


/*  open_one_file for opening one input or output file  */


FILE *open_one_file(char *root, char *extension, char *mode)

{
  char filename[35], *io;
  FILE *fp;

  strcpy (filename, root);
  strcat (filename, ".");
  strcat (filename, extension);

  io = (*mode == 'r') ?  " input" : "output";

  fp = fopen (filename, mode);

  if (fp)
  {
    printf("     %s    (%6s) \n", filename, io);
    return fp;
  }

  else
  {
    printf("\n***** Error - can\'t open %s file:  %s \n", io, filename);
    exit(1);
    return (0);
  }

}


/**********************************************************************/
/**********************************************************************/


void set_keywords (void)

{
  strcpy( title.keywords[1],  "title");
  strcpy( title.keywords[2],  "units");
  strcpy( title.keywords[3],  "unit");
  strcpy( title.keywords[4],  "rotational symmetry");
  strcpy( title.keywords[5],  "planar symmetry");
  strcpy( title.keywords[6],  "with axis");
  strcpy( title.keywords[7],  "without axis");
  strcpy( title.keywords[8],  "electrostatic lens");
  strcpy( title.keywords[9],  "cathode");
  strcpy( title.keywords[10], "ion emission");
  strcpy( title.keywords[11], "gas ion emission");
  strcpy( title.keywords[12], "liquid metal ion emission");
  strcpy( title.keywords[13], "magnetic lens");
  strcpy( title.keywords[14], "space charge");
  strcpy( title.keywords[15], "relativity");
  strcpy( title.keywords[16], "energy spread");
  strcpy( title.keywords[17], "iccg accuracy");
  strcpy( title.keywords[18], "emission edge definition");
  strcpy( title.keywords[19], "save trajectories");
  strcpy( title.keywords[20], "exit plane");
  strcpy( title.keywords[21], "entrance plane");
  strcpy( title.keywords[22], "region");
  strcpy( title.keywords[23], "temperature");
  strcpy( title.keywords[24], "work function");
  strcpy( title.keywords[25], "richardson constant");
  strcpy( title.keywords[26], "emission ability");
  strcpy( title.keywords[27], "mass");
  strcpy( title.keywords[28], "charge");
  strcpy( title.keywords[29], "heat of evaporation");
  strcpy( title.keywords[30], "ionisation potential");
  strcpy( title.keywords[31], "ionization potential");
  strcpy( title.keywords[32], "lmis coefficient");
  strcpy( title.keywords[33], "tip radius");
  strcpy( title.keywords[34], "protrusion length");
  strcpy( title.keywords[35], "shape factor");
  strcpy( title.keywords[36], "emission current");
  strcpy( title.keywords[37], "liquid density");
  strcpy( title.keywords[38], "surface tension");
  strcpy( title.keywords[39], "axial flux densities");
  strcpy( title.keywords[40], "position");
  strcpy( title.keywords[41], "excitation");
  strcpy( title.keywords[42], "rays");
  strcpy( title.keywords[43], "cycles");
  strcpy( title.keywords[44], "time step factor");
  strcpy( title.keywords[45], "convergence");
  strcpy( title.keywords[46], "damping");
  strcpy( title.keywords[47], "mesh");

}


/**********************************************************************/
/**********************************************************************/


void check_spelling_of_keywords (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while (fgets (ctest0, 132, dat_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keywords (ctest, 47);

    if (strlen(ctest) == 0) continue;

    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .dat file\n",line);
      exit(1);
    }
    else if (icheck == 47)  break;
  }

  if (icheck != 47)
  error_message("Keyword MESH has not been specified in .dat file");

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


void reset_ctest (char ctest[], char ctest0[], int k)

{
  int i, j, ispace = 0;

  /* check if there are double slashes in the line */
  /* and remove the charaters afterwards           */

  for (i = 0; i < k; ++i)
  if (ctest0[i] == '/' && ctest0[i+1] == '/')
  {
    ctest0[i] = '\0';
    for (j = i+1; j <= k; ++j)  ctest0[j] = ' ';
    break;
  }

  /* set the number of spaces at the beginning of the line */

  for (i = 0; i <= k; ++i)
  {
    ispace = i;
    if (!isspace(ctest0[i])) break;
  }

  /* remove spaces at the beginning of the line and change to lower case */

  for (i = 0; i <= k-ispace; ++i)
    ctest[i] = (char)tolower ((int)ctest0[i+ispace]);

}


/**********************************************************************/
/**********************************************************************/


int check_keywords (char ctest[], int it)

{
  int  i, k = 0, length;

  /* loop for each keyword and compare with ctest */

  for (i = 1; i <= it; ++i)
  {
    length = strlen(title.keywords[i]);
    if (!strncmp(ctest, title.keywords[i], length))
    {
      k = i;
      break;
    }
  }

  return k;

}


/*********************************************************************/
/*********************************************************************/


/* allocate_memory for allocating memory dynamically for source arrays */

void allocate_memory(void)

{

  printf ("\nAllocating memory for arrays\n");

  param.zc    = new_double_vector(0, NMAX+1);
  param.rc    = new_double_vector(0, NMAX+1);
  param.cj    = new_double_vector(0, NMAX+1);
  param.zx    = new_double_vector(0, NMAX+1);
  param.sx    = new_double_vector(0, NMAX+1);
  param.slg   = new_double_vector(0, NMAX+1);
  param.slx   = new_double_vector(0, NMAX+1);
  param.cisa  = new_double_vector(0, NMAX+1);
  param.alpha = new_double_vector(0, NMAX+1);

  table.alpha = new_double_vector(0, NMAX+2);
  table.cisa  = new_double_vector(0, NMAX+2);
  table.beta  = new_double_vector(0, NMAX+2);

  table.alphai = new_double_vector(0, MMAX+1);
  table.betai  = new_double_vector(0, MMAX+1);

}


/*********************************************************************/
/*********************************************************************/


double *new_double_vector( int nl, int nh)
{
  double *p;

  p = (double *)malloc( (nh-nl+1)*sizeof(double) );
  if (p == NULL)
  {
    printf("Out of memory while setting new double vector\n");
    exit(1);
  }

  return p-nl;
}


/*********************************************************************/
/*********************************************************************/


void delete_double_vector( double *p, int nl)
{
  free( (void *)(p+nl) );
}


/**********************************************************************/
/**********************************************************************/


/*  read_title for reading title  */


void read_title(void)

{
  double value[50];

  fgets (title.title, 132, par_file);

  /* skip over six lines on par_file */

  read_line (par_file, value);
  read_line (par_file, value);
  read_line (par_file, value);
  read_line (par_file, value);
  read_line (par_file, value);
  read_line (par_file, value);

}


/**********************************************************************/
/**********************************************************************/


/*  error_message for writing an error message  */
/*                and terminating the program   */


void error_message(char s[])

{
  printf ("\nError - ");
  printf (s);
  printf ("\n");
  exit (1);
}


/**********************************************************************/
/**********************************************************************/


/*  read_line for reading the next line of data

    inputs:   unit = unit number

    outputs:  value[1...nvalues] = data values read
              return value       = number of data values read
*/


int read_line(FILE *unit, double value[])

{
  char a[251];
  int  nvalues, nindex, k, nread;
  int  nc;
 

    /*  read next line of data from unit into array a  */

  fgets (a, 250, unit);

    /*  read data values into (value[k], k = 1, nvalues)  */

  nvalues = 0;
  nindex  = 0;
  for (k = 1; k < 50; ++k)
  {   
    nread = sscanf (a+nindex, "%lg%n", &value[k], &nc);
    if (nread < 1) break;
    nindex += nc;
    ++nvalues;
  }

  return nvalues;

}


/**********************************************************************/
/**********************************************************************/


/*  read_source_parameters for reading the source parameters  */
/*  computed from Program SOURCEV                             */


void read_source_parameters(void)

{
  int    nvalues, l = 0, lt = 0;
  double value[50], vcat;
  double dslg, sxmax = 0.0, *slg2, *dsxg, ax[3];
  char   line[251];

  slg2  = new_double_vector (0, NMAX+2);
  dsxg  = new_double_vector (0, NMAX+2);

  /*  read if it is a rotational symmetry source or a planar source  */

  param.sym = 1;  /* set param.sym = 1 for rotational symmetry */

  read_rotational_symmetry();
  read_planar_symmetry();

  read_liquid_metal_ion_emission();

  /*  read final potential va of source  */

  do
  {
    nvalues = read_line (par_file, value);
    if ( l == 0) vcat = (double)value[2];
    if (nvalues == 2) param.va = (double)(value[2]-vcat);
    ++l;
  }
  while (nvalues != 1);

  /* read cathode temperature and energy spread from par_file */

  if (param.lmis == 'n')  read_cathode_temperature();
  read_energy_spread();

  /* read optical properties of source from opt_file */

  /* skip over 7 lines */

  read_line (opt_file, value);
  read_line (opt_file, value);
  read_line (opt_file, value);
  read_line (opt_file, value);
  read_line (opt_file, value);
  read_line (opt_file, value);
  read_line (opt_file, value);

  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.dcr);
  param.dcr *= 1.e-6;                      /* in metres */
  read_line (opt_file, value);
  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.zcr);        /* in either mm or um */
  read_line (opt_file, value);
  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.cs3);
  param.cs3 *= 1.e-3;                       /* in metres */
  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.cs5);
  param.cs5 *= 1.e-3;                       /* in metres */
  read_line(opt_file, value);
  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.cc0);
  param.cc0 *= 1.e-3;                       /* in metres */
  fgets (line, 250, opt_file);
  sscanf(line+36,"%lg",&param.cc1);
  param.cc1 *= 1.e-3;                       /* in metres */

  /*  read trajectory parameters at the exit plane of source  */

  /* skip over 8 lines */

  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);
  read_line(opt_file, value);

  fgets(line, 250, opt_file);
  param.units = line[11];
  param.zcr = (param.units == 'm') ? 1.e-3*param.zcr
                                   : 1.e-6*param.zcr;     /* in metres */

  read_line(opt_file, value);

  do
  {
    nvalues = read_line(opt_file, value);
    if (nvalues == 5)
    {
      ++lt;
      if (param.units == 'u')
      {
        param.zc[lt] = 1.e-6*(double)value[1];
        param.rc[lt] = 1.e-6*(double)value[2];
        param.zx[lt] = 1.e-6*(double)value[4];
      }
      else
      {
        param.zc[lt] = 1.e-3*(double)value[1];
        param.rc[lt] = 1.e-3*(double)value[2];
        param.zx[lt] = 1.e-3*(double)value[4];
      }
      param.cj[lt] = 1.e4*(double)value[3];
      param.sx[lt] = (double)value[5];
    }
    else  break;
  }
  while (1);

  /* set maximum valus of sx */

  dslg = (param.sx[1]+param.sx[2]+param.sx[3])/6.0;
  for (l = 1; l <= lt; ++l)
    if (param.sx[l]*dslg > 0.0 && sxmax < fabs(param.sx[l]))
    {
      sxmax = fabs(param.sx[l]);
      param.lt0 = l;
    }

  /* if param.lt0 < 8, write the error message */

  if (param.lt0 < 8)  error_message
  ("Not enough rays in computing brightness, re-run SOURCEA with more rays");

  /* set gaussian beam slopes slg */

  for (l = 1; l <= param.lt0; ++l)
  {
    param.slg[l] = (double)l * fabs(dslg);
    slg2[l]      = param.slg[l] * param.slg[l];
    dsxg[l]      = (fabs(param.sx[l])-param.slg[l])/param.slg[l];
  }

  /* compute aberration coefficient in angle csa and correct beam slopes */
  /* with the aberrection coeffient csa                                  */

  least_fit_polynomial(dsxg, slg2, ax, param.lt0, 2);
  param.csa = ax[2];

  param.slx[0] = 0.0;
  for (l = 1; l <= param.lt0; ++l)
  {
    param.slx[l] = param.slg[l] * (1.0 + param.csa*param.slg[l]*param.slg[l]);
    if (fabs(param.slx[l]) < fabs(param.slx[l-1]))
    {
      param.lt0 = l - 1;
      break;
    }

  }

  delete_double_vector (slg2, 0);
  delete_double_vector (dsxg, 0);

}


/**********************************************************************/
/**********************************************************************/


/* read_rotational_symmetry for reading if this is a rotational symmetric system */

void read_rotational_symmetry(void)

{
  int  it, ifound ;
  char line[133];

  /* find a line starting with "rotational symmetry" */

  ifound = find_line(dat_file, "rotational symmetry", line, &it);

  if (ifound)  param.sym = 1;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_planar_symmetry for reading if this is a planar symmetric system */

void read_planar_symmetry(void)

{
  int  it, ifound ;
  char line[133];

  /* find a line starting with "planar symmetry" */

  ifound = find_line(dat_file, "planar symmetry", line, &it);

  if (ifound)  param.sym = 0;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_liquid_metal_ion_emission for reading the parameters of lmis */

void read_liquid_metal_ion_emission(void)

{
  int    it, ifound;
  char   line[133];

  /* find a line starting with "liquid metal ion emission" */

  ifound = find_line(dat_file, "liquid metal ion emission", line, &it);

  if (ifound)   param.lmis = 'y';
  else          param.lmis = 'n';

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_cathode_temperature for reading temperature at centre of cathode */

void read_cathode_temperature(void)

{
  int    i1, it, ifound, length;
  char   line[133];
  double value;

  /* find a line starting with "temperature" */

  ifound = find_line(par_file, "temperature", line, &it);

  if (ifound)
  {
    length = strlen(line);
    sscanf (line+length-12, "%lg%n", &value, &i1);

    param.tc = (double)value;
  }
  else  error_message ("Cathode Temperature has not been specified");

  rewind (par_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_energy_spread for reading initial energy spread from the source */

void read_energy_spread(void)

{
  int    i1, it, ifound, length;
  char   line[133];
  double value;

  /* find a line starting with "energy spread"*/

  ifound = find_line(par_file, "energy spread", line, &it);

  if (ifound)
  {
    length = strlen(line);
    
    sscanf (line+length-12, "%lg%n", &value, &i1);

    param.dv = (double)value;
  }
  else  error_message ("Energy Spread has not been specified");

  rewind (par_file);

}


/**********************************************************************/
/**********************************************************************/


int find_line(FILE *fp, char key_word[41], char line[], int *it)

{
  int  i, ifound = 0, line_number, length, ispace = 0;
  char word[133];

  length = strlen(key_word);

  if (length > 40)  error_message ("key word too long");
  else  *it = length;

  line_number = 0;

  while (fgets (line, 132, fp) != NULL)
  {
    ++line_number;

    for (i = 0; i <= 132; ++i)
    {
      ispace = i;
      if (!isspace(line[i])) break;
    }

    for (i = 0; i < length; ++i) word[i] = (char)tolower (line[i+ispace]);

    if (!strncmp(key_word, word, length))
    {
      *it += ispace;
      ifound = 1;
      break;
    }
  }

  if (ifound)  return (line_number);
  else         return (0);

}


/**********************************************************************/
/**********************************************************************/


/* least_fit_polynomial for setting the polynomial coefficients */
/* using the least squares fit method                           */


void least_fit_polynomial(double z[], double s[], double a[], int l, int n)

{
  int    i, j, k, m;
  double xn[10], yn[4], ysum, xsum;

  /* set arrays xn and yn */

  k = 0;
  for (i = 1; i <= n; ++i)
  {
    ysum = 0.0;
    for (j = 1; j <= l; ++j)  ysum += z[j] * pow(s[j], (double)(i-1));
    yn[i] = ysum;
    for (m = 1; m <= n; ++m)
    {
      ++k;
      xsum = 0.0;
      for (j = 1; j <= l; ++j) xsum += pow(s[j], (double)(i+m-2));
      xn[k] = xsum;
    }
  }

  /* solve full matrix equation using Gaussian elimination method */

  solve_full_matrix_equation(xn, yn, n);

  /* set values yn to array a */

  for (i = 1; i <= n; ++i)  a[i] = yn[i];

}


/**********************************************************************/
/**********************************************************************/


/* solve_full_matrix_equation for solving the full matrix equation */
/* using the gaussian elimination and backward substitution method */


void solve_full_matrix_equation(double a[], double b[], int ll)

{
  int    l0, l2, ia, i1, i2, la, lb, lc, ma, i, k, l, n;
  double x, y;

  /* set various constants */

  l0 = ll - 1;
  l2 = ll * ll;

  /* step 1 - gaussian elimination */

  ia = -ll;

  for (l = 1; l <= l0; ++l)
  {
    ia += ll;
    i1 = ia + l;
    i2 = ia + ll;
    x  = a[i1];
    if (x == 0.0) error_message ("diagonal element of matrix is zero ");

    for (i = i1; i <= i2; ++i) a[i] = a[i] / x;

    b[l] = b[l]/x;
    la   = l+1;
    ma   = (l-1)*ll;

    for (k = la; k <= ll; ++k)
    {
      ma += ll;
      y  = a[ma+l];
      for ( n = l; n <= ll; ++n) a[n+ma] -= y * a[ia+n];
      b[k] = b[k] - y*b[l];
    }
  }

  /* step 2 - backward substitution */

  b[ll] = b[ll] / a[l2];
  la = ll;
  for (l = 1; l <= l0; ++l)
  {
    la -= 1;
    lb = la * ll;
    lc = lb - l + 1;
    x  = b[la];
    i  = la;
    for (k = lc; k <= lb; ++k) x -= a[k] * b[++i];

    /* reset appropriate element of b to store the solutions */

    b[la] = x;
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_and_plot_brightness for computing and plotting brightness */
/* as a function of the beam half angle                              */

void compute_and_plot_brightness(void)

{
  compute_current_contained();

  compute_brightness_table();

  plot_brightness_funtion();

}


/**********************************************************************/
/**********************************************************************/


/* compute_current_contained for computing the value of current/solid angle */
/* contained in each trajectory                                             */

void compute_current_contained(void)
{
  int    l;
  double pi, dz, dr, dl, ci[NMAX+1];

  /* loop for each trajectory slope */

  pi = 4.0*atan(1.0);
  for (l = 1; l <= param.lt0; ++l)
  {
    /* compute current for each trajectory */

    if (param.sym)
    {
      if (l == 1)  ci[l] = pi*param.rc[l]*param.rc[l]*param.cj[l];
      else
      {
        dr    = param.rc[l] - param.rc[l-1];
        dz    = param.zc[l] - param.zc[l-1];
        dl    = sqrt(dz*dz + dr*dr);
        ci[l] = ci[l-1] + pi*(param.rc[l]+param.rc[l-1])*dl*param.cj[l];
      }
    }
    else
    {
      if (l == 1)  ci[l] = 2.*param.rc[l]*param.cj[l];
      else
      {
        dr    = param.rc[l] - param.rc[l-1];
        dz    = param.zc[l] - param.zc[l-1];
        dl    = sqrt(dz*dz + dr*dr);
        ci[l] = ci[l-1] + 2.*dl*param.cj[l];
      }
    }

    /* compute current/solid angle */

    param.alpha[l] = atan(param.slx[l]);
    param.cisa[l]  = ci[l]/(2.0*pi*(1.0-cos(param.alpha[l])));
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_brightness_table for computing a table of brightness values */

void compute_brightness_table(void)

{
  int    l, k = 0, nal = 1, ni, nal0;
  double *aux1, *aux2;
  double alpham0, dalpha, *alpha2;
  double slx0, slg0, *slgl, pi, sdvv, cjc, dcs, dcc, deff, deff2;

  aux1   = new_double_vector (0, 2*NMAX+1);
  aux2   = new_double_vector (0, 2*NMAX+1);
  alpha2 = new_double_vector (0, NMAX+2);
  slgl   = new_double_vector (0, NMAX+2);

  printf("\nWe are now composing a table of brightness values\n");

  /* set two auxiliary arrays for storing angle and current/solid angle */
  /* and the angle values are chosen from negative to positive          */

  for (l = param.lt0; l >= 1; --l)
  {
    ++k;
    aux1[k] = -param.alpha[l] * param.alpha[l];
    aux2[k] = param.cisa[l];
  }

  for (l = 1; l <= param.lt0; ++l)
  {
    ++k;
    aux1[k] = param.alpha[l] * param.alpha[l];
    aux2[k] = param.cisa[l];
  }

  /* enter maximum beam half angle and increment */

  alpham0 = param.alpha[param.lt0];
  while (1)
  {
    printf("\nEnter maximum alpha      (in mrad):\n");
    table.alref = 1.e-3 * get_double (1.e3*alpham0);
    if (table.alref > alpham0) table.alref = alpham0;
    if (table.alref > 0.0)  break;
    else printf("\nmaximum alpha can not be zero or negative, reset please!\n");
  }

  while (1)
  {
    printf("\nEnter increment of alpha (in mrad):\n");
    dalpha = 1.e-3 * get_double (1.e3*table.alref/100.);

    if (dalpha > 0)
    {
      ni = (int)(table.alref/dalpha+1.0);
      if (ni <= (int)NMAX)  break;
      else  printf("\nIncrement is set too small, reset please!\n");
    }
  }

  /* set values of beam half angle alpha to be used in the table */

  tstrat:
  table.alpha[1] = 0.0;
  for (l = 2; l <= (int)NMAX; ++l)
  {
    table.alpha[l] = table.alpha[l-1] + dalpha;
    if (table.alpha[l] > alpham0)  break;
    table.lt = l;
  }

  /* check if there are enough points */

  if (table.lt <= ((int)NMAX-1)/2)
  {
    dalpha *= 0.5;
    nal    *= 2;
    ni      = 2*(ni-1) + 1;
    goto tstrat;
  }
    
  /* interpolate values of current/solid angle at points alpha0[l] */
  /* using cubic spline method                                     */

  for (l = 1; l <= table.lt; ++l)  alpha2[l] = table.alpha[l]*table.alpha[l];

  interpolate_using_cubic_spline
  (alpha2, table.cisa, table.lt, aux1, aux2, 2*param.lt0);

  /* set the corresponding gaussian angle alphag[l] */

  slx0 = tan(table.alpha[2]);
  slg0  = slx0*(1.0-param.csa*slx0*slx0);
  for (l = 1; l <= table.lt; ++l) slgl[l] = (double)(l-1)*slg0;

  /* write title, source parameters and brightness table on bri_file */

  fputs (title.title, bri_file);
  fprintf(bri_file, "\n\n");
  if (param.lmis == 'n')
  fprintf(bri_file, "\nCathode temperature         Tc ( K) = %12.1f\n",
          param.tc);
  else
  fprintf(bri_file, "\nLiquid metal ion source\n");
  fprintf(bri_file, "\nEnergy spread               dV (eV) = %15.4f\n",
          param.dv);
  fprintf(bri_file, "\nDiameter of crossover   Dcross (um) = %17.6f\n",
          1.e6*param.dcr);
  if (param.units == 'u')
    fprintf(bri_file, "\nPosition of crossover   Zcross (um) = %17.6f\n",
            1.e6*param.zcr);
  else
    fprintf(bri_file, "\nPosition of crossover   Zcross (mm) = %17.6f\n",
            1.e3*param.zcr);
  fprintf(bri_file, "\nSpherical ab coeficient     Cs (mm) = %15.4f\n",
          1.e3*param.cs3);
  fprintf(bri_file, "\n                           Cs5 (mm) = %15.4e\n",
          1.e3*param.cs5);
  fprintf(bri_file, "\nChromatic ab coeficient Cc(1/2)(mm) = %15.4f\n",
          1.e3*param.cc0);
  fprintf(bri_file, "\n                         Cc(1) (mm) = %15.4f\n",
          1.e3*param.cc1);

  fprintf(bri_file, "\n\n");
  fprintf(bri_file, "Computed Brightness as a Function of Beam Half Angles\n\n\n");
  fprintf(bri_file, "    Beam        Beam         Sph ab");
  fprintf(bri_file, "       Chrom ab      Effective   Effective\n");
  fprintf(bri_file, "    half     current           disc");
  fprintf(bri_file, "           disc      crossover  brightness\n");
  fprintf(bri_file, "   angle                   diameter");
  fprintf(bri_file, "       diameter       diameter\n\n");
  if (param.sym)
  fprintf(bri_file, "  (mrad)  (microamp)           (um)");
  else
  fprintf(bri_file, "  (mrad)      (uA/m)           (um)");
  fprintf(bri_file, "           (um)           (um)  (A/cm2/sr)\n\n");

  pi = 4.0*atan(1.0);
  sdvv = sqrt(param.dv/param.va);
  for (l = 1; l <= table.lt; ++l)
  {
    cjc   = table.cisa[l] * 2.0*pi*(1.0-cos(table.alpha[l]));
    dcs   = (l == 1) ? 0.0
          : set_diameter_of_spherical_disc(slgl[l]);
    dcc   = 2.0 * fabs((param.cc0+param.cc1*sdvv)*sdvv)*slgl[l];
    deff2 = param.dcr*param.dcr + dcs*dcs + dcc*dcc;
    deff  = sqrt(deff2);
    if (param.sym)
      table.beta[l] = 1.e-4*table.cisa[l]/(0.25*pi*deff2);
    else
      table.beta[l] = 1.e-4*table.cisa[l]/deff;
    nal0  = nal*(l/nal);
    if (l <= ni && (l-1) == nal0)
    fprintf(bri_file,"%8.3f%12.4e%15.5f%15.5f%15.5f%12.4e\n",
    1.e3*table.alpha[l], 1.e6*cjc, 1.e6*fabs(dcs), 1.e6*fabs(dcc),
    1.e6*fabs(deff), table.beta[l]);
  }

  delete_double_vector (aux1, 0);
  delete_double_vector (aux2, 0);
  delete_double_vector (alpha2, 0);
  delete_double_vector (slgl, 0);

}


/**********************************************************************/
/**********************************************************************/


/* interpolate_using_cubic_spline for interpolating a set of data */
/* using cubic spline method                                      */


void interpolate_using_cubic_spline(double xi[], double yi[], int ni,
     double x[], double y[], int n)

{
  int    i, j, jp;
  double *s, *t, *u;
  double h, a, b, c, d, d1, d2;

  s  = new_double_vector (0, NMAX+2);
  t  = new_double_vector (0, NMAX+2);
  u  = new_double_vector (0, NMAX+2);

  /*  calculate cubic spline coefficients s[]  */

  calculate_cubic_spline_coefficients (x, y, n, s, t, u);

  /*  initialise i and j  */
  /*  j is used in accessing elements of z, y and s   */
  /*  i is used in accessing elements of   xi and yi  */

  i = 1;
  j = 0;

  /*  calculate interpolation coefficients  */

  do
  {
    loop1:
    ++j;
    h  = x[j+1] - x[j];
    a  = s[j]   / (6.0*h);
    b  = s[j+1] / (6.0*h);
    c  = y[j]/h   - s[j]*h/6.0;
    d  = y[j+1]/h - s[j+1]*h/6.0;
    jp = j+1;

    loop2:
    if (xi[i] > x[1] && xi[i] < x[n])
    {

      /*  if xi[i] is less than x[j+1], calculate yi[i]  */

      if (xi[i] <= x[jp])
      {
        d1    = x[jp] - xi[i];
        d2    = xi[i] - x[j];
        yi[i] = a*d1*d1*d1 + b*d2*d2*d2 + c*d1 + d*d2;
      }

      /*  if xi[i] is greater than x[j+1], increase j by 1  */
      /*  and recalculate interpolation coefficients        */

      else goto loop1;
    }
    else
    {
      if (xi[i] <= x[1]) yi[i] = y[1];
      if (xi[i] >= x[n]) yi[i] = y[n];
    }

    /*  increment i by 1  */

    ++i;

    /*  if i is less than or equal to ni, goto loop2  */
    /*  if i is larger than ni break out of loop      */

    if (i <= ni) goto loop2;
    else break;

  } while (1);

  delete_double_vector (s, 0);
  delete_double_vector (t, 0);
  delete_double_vector (u, 0);

}


/**********************************************************************/
/**********************************************************************/


/*  calculate_cubic_spline_coefficients for calculating  */
/*  cubic splinein coefficients s, t, u   */


void calculate_cubic_spline_coefficients(double x[], double y[], int n,
     double s[], double t[], double u[])

{
  int    i, j, i0, n1, n2;
  double p;

  /*  set coefficients u  */

  n1 = n - 1;
  for (i = 1; i <= n1; ++i) u[i] = x[i+1] - x[i];

  /*  set coefficients s and t of symmetric matrix equation  */

  for (i = 2; i <= n1; ++i)
  {
    s[i] = 6.0 * ((y[i+1]-y[i])/u[i] - (y[i]-y[i-1])/u[i-1]);
    t[i] = 2.0 * (u[i-1]+u[i]);
  }

  /*  solve symmetric matrix equation  */

  /*  step 1 - gaussian elimination */

  for (i = 3; i <= n1; ++i)
  {
    i0   = i-1;
    p    = u[i0]/t[i0];
    s[i] = s[i] - p*s[i0];
    t[i] = t[i] - p*u[i0];
  }

  /*  step 2 - backward substitution */

  s[n1] = s[n1] / t[n1];
  n2    = n-2;
  for (j = 2; j <= n2; ++j)
  {
    i    = n - j;
    s[i] = (s[i]-u[i]*s[i+1]) / t[i];
  }

  /*  insert the zero end curvature conditions s[1] = s[n] = 0.0  */

  s[1] = 0.0;
  s[n] = 0.0;

}


/**********************************************************************/
/**********************************************************************/


/* set_diameter_of_spherical_disc for setting the minimum spot diameter */
/* caused by both the third- and fifth-order spherical ab coefficients  */

double set_diameter_of_spherical_disc(double slope)

{
  double sl2, sl3, a3, a5, c, dc, dab;

  /* set some variables */

  sl2 = slope * slope;
  sl3 = slope * sl2;
  a3  = param.cs3 * sl3;
  a5  = param.cs5 * sl3 * sl2;

  /* compute the coefficient c for the minimum diameter of spherical disc */
  /* using Newton's iteration method                                      */

  c = 0.5;
  while (1)
  {
    dab = 4.0*(a3+2.0*a5*c*c)*c*c*c;
    dc = (a3*(c+c-1.0) + a5*(((4.0*c-3.0)*c+2.0)*c-1.0))
       / (2.0*a3+a5*((12.0*c-6.0)*c+2.0));
    if (fabs(dc) <= 1.e-6) break;
    c -= dc;
  }

  return (dab);
    
}


/**********************************************************************/
/**********************************************************************/


/* plot_brightness_function for plotting brightness as a function of */
/* beam half angles                                                  */

void plot_brightness_funtion(void)
{

  read_plot_data();

  initialise_graphics();

  plot_brightness_curve();

  write_title();
 
  emfin();

}


/**********************************************************************/
/**********************************************************************/


/*  read_plot_data for reading plot data from terminal  */
/*  zcen = z coordinates of centre point of plot        */
/*  rcen = r coordinates of centre point of plot        */
/*  xmin = mimimum horizontal value of plot             */
/*  xmax = maximum horizontal value of plot             */
/*  ymin = mimimum vertical value of plot               */
/*  ymax = maximum vertical value of plot               */


void read_plot_data(void)

{
  int    key;
  double bxmax, width, height;

  printf("\nWe are now plotting a diagram of brightness vs beam half angle\n");

  /*  interpolate brightness at equally spaced positions of alpha  */
  /*  using cubic spline method                                    */

  interpolate_brightness_distribution();

  /*  find minimum and maximum values of bx  */

  find_maximum_values(&bxmax, table.beta);

  /*  enter plotting range of z  */

  printf 
  ("\nEnter plotting maximum alpha on horizontal axis (in mrad):\n");
  plot.xmax = 1.e-3*get_double(1.e3*table.alref);

  plot.xmin  = 0.0;

  printf ("\nEnter number of intervals on horizontal axis\n");

  plot.intz = get_int(10);

  printf 
  ("\nEnter plotting maximum Beta on vertical axis (in A/cm2/sr):\n");
  plot.ymax = get_double (bxmax);

  plot.ymin = 0.0;

  printf ("\nEnter number of intervals on vertical axis:\n");
  plot.intr = get_int(10);

  /*  set centre position zcen and rcen      */
  /*      scale factor in z and r direction  */

  plot.zcen = 0.5*(plot.xmin+plot.xmax);
  plot.rcen = 0.5*(plot.ymin+plot.ymax);

  width  = 0.24;
  height = 0.18;

  plot.zscale = 0.75*width /(plot.xmax-plot.xmin);
  plot.rscale = 0.75*height/(plot.ymax-plot.ymin);

  /*  read plot types (graphics terminal or pen plotter)  */

  printf("\nDo you require screen output ? (y/n)\n");

  do
  {
    key = read_key('y');
    if( key == 'y')  plot.igt = 1;
    if( key == 'n')  plot.igt = 0;
  }
  while( key != 'n' && key != 'y');

  printf("\nDo you require plotter output ? (h = HPGL, p = PostScript or n = None)\n");

  do
  {
    plot.ihp = 0;
    plot.ips = 0;
    key = read_key('n');
    if( key == 'y' || key == 'h') plot.ihp = 1;
    if( key == 'p') plot.ips = 1;
  }
  while( key != 'n' && key != 'y' && key != 'h' && key != 'p');

}


/**********************************************************************/
/**********************************************************************/


/*  interpolate_brightness_distribution for interpolating the potentials  */
/*  at equally spaced positions using cubic spline method                 */


void interpolate_brightness_distribution(void)

{
  int    i;
  double h;

  /*  divide alpha axis in the range from alpha[1] to alpha [lt]  */
  /*  into MMAX-1 equal intervals                                 */

  h = (table.alpha[table.lt]-table.alpha[1])/(double)(MMAX-1);
  table.alphai[1] = table.alpha[1];
  for (i = 2; i < (int)MMAX; ++i) table.alphai[i] = table.alphai[i-1] + h;
  table.alphai[(int)MMAX] = table.alpha[table.lt];

  /*  calculate the brightness values at each position of alphai  */
  /*  using a cubic spline curve as an interpolating function     */

  interpolate_using_cubic_spline
  (table.alphai, table.betai, (int)MMAX, table.alpha, table.beta, table.lt);

}


/**********************************************************************/
/**********************************************************************/


/*  find_maximum_values for obtaining maximum value  */


void find_maximum_values (double *zmax, double z[])

{
  int i;

  *zmax = z[table.lt];

  for (i = 1; i < table.lt; ++i)  if (*zmax < z[i]) *zmax = z[i];

}


/**********************************************************************/
/**********************************************************************/


/*  initialise_graphics for initialising the graphics software  */


void initialise_graphics(void)

{
  double wscale, hscale;

  /*  initialize graphics hardware  */

  eminit (plot.igt, plot.ihp, plot.ips, &plot.width, &plot.height);

  /*  set coordinates of plotter window  */

  wscale = plot.width /plot.zscale;
  hscale = plot.height/plot.rscale;
  plot.zmin = plot.zcen  -  0.525*wscale;
  plot.zmax = plot.zcen  +  0.525*wscale;
  plot.rmin = plot.rcen  -  0.525*hscale;
  plot.rmax = plot.rcen  +  0.525*hscale;

  /*  set plot boundary parameter  */

  boun.ya = plot.rmin + 0.075*hscale;
  boun.yb = plot.rmax - 0.075*hscale;

  /*  set plotter window  */

  emwind (plot.zmin, plot.zmax, plot.rmin, plot.rmax);

  /*  draw box around plot  */

  empen(BLACK);
  plot_box (plot.zmin, plot.zmax, plot.rmin, plot.rmax);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_box for drawing a box around the plot  */


void plot_box(double xmin, double xmax, double ymin, double ymax)

{
  emmove ( xmin, ymin);
  emdraw ( xmax, ymin);
  emdraw ( xmax, ymax);
  emdraw ( xmin, ymax);
  emdraw ( xmin, ymin);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_line for drawing one line joining a set of points  */


void plot_line(double x[], double y[], int n1, int n2)

{
  int    n;
  double xp, yp;

  emmove (x[n1], y[n1]);

  for (n = n1+1; n <= n2; ++n)
  {
    if (y[n] < boun.ya)
    {
      if (y[n-1] >= boun.ya)
      {
        yp = boun.ya;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emdraw(xp, yp);
      }
    }
    else  if (y[n] > boun.yb)
    {
      if (y[n-1] <= boun.yb)
      {
        yp = boun.yb;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emdraw(xp, yp);
      }
    }
    else
    {
      if (y[n-1] < boun.ya)
      {
        yp = boun.ya;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emmove(xp, yp);
      }
      else  if (y[n-1] > boun.yb)
      {
        yp = boun.yb;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emmove(xp, yp);
      }
      else  emdraw(x[n], y[n]);
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/*  plot_brightness_curve for ploting the brightness  */
/*  as a function of beam half angles                 */

    
void plot_brightness_curve(void)

{
  double dz, dr;
  char   c[19];

  /*  plot axes  */

  dz = 0.01*(plot.xmax-plot.xmin);
  dr = 0.01*(plot.ymax-plot.ymin);

  empen(BLACK);
  plot_axis (plot.xmin, plot.xmax, plot.ymin,  dr, plot.intz, 0);
  plot_axis (plot.xmin, plot.xmax, plot.ymax, -dr, plot.intz, 0);
  plot_axis (plot.ymin, plot.ymax, plot.xmin,  dz, plot.intr, 1);
  plot_axis (plot.ymin, plot.ymax, plot.xmax, -dz, plot.intr, 1);

  /*  plot brightness curve  */

  empen(THICK_RED);
  plot_line (table.alphai, table.betai, 1, MMAX);

  /* write out z and v values */

  empen(BLACK);
  emtext (31, 4, "Beam half angle (mrad)");

  sprintf (c, "%10.3f", 1000.*plot.xmin);
  emtext ( 4, 4, c);
  
  sprintf (c, "%10.3f", 1000.*plot.xmax);
  emtext (65, 4, c);
  
  emtext (1, 22, "Brightness");
  emtext (1, 20, " A/cm2/sr");
  
  sprintf (c, "%9.2e", plot.ymin);
  emtext (1, 6, c);
  
  sprintf (c, "%9.2e", plot.ymax);
  emtext (1, 35, c);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_axis for plotting either z or r axis  */


void plot_axis(double x1, double x2, double y, double dy, int intx, int k)

{
  int    i;
  double dx, x;

  dx = (x2-x1)/(double)intx;

  if (k == 0)
  {
    emmove (x1, y);
    emdraw (x1, y+dy);
    x = x1;
    for (i = 1; i <= intx; ++i)
    {
      emmove (x, y);
      x = x + dx;
      emdraw (x, y);
      emdraw (x, y+dy);
    }
  }
  else
  {
    emmove (y, x1);
    emdraw (y+dy, x1);
    x = x1;
    for (i = 1; i <= intx; ++i)
    {
      emmove (y, x);
      x = x + dx;
      emdraw (y, x);
      emdraw (y+dy, x);
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/*  write_title for writing title on plot  */


void write_title(void)

{
  int icol, irow;

  empen(BLACK);

  /*  calculate starting position for writing out title  */

  icol = 41 - strlen(title.title)/2;
  irow = 39;

    /*  write title on plot  */

  emtext (icol, irow, title.title);

}


/**********************************************************************/
/**********************************************************************/


int read_key(int old_value)

{
  /* returns ASCII value of the first letter entered from keyboard */

  char line[102];
  char response;
  int  key, max = 100;
  int  not_empty;

  fflush(NULL);

  printf("Enter a letter or press ENTER to accept %c:  ", old_value);

  not_empty = getline(line, max) - 1;

  if(not_empty)
  {
    sscanf(line,"%c",&response);
    key = tolower((int)response);
  }
  else  key = old_value;

  return key;

}


/**********************************************************************/
/**********************************************************************/


int getline(char *line, int max)

{
  /* gets a line of input from the keyboard */

  if(fgets(line,max,stdin) == NULL)
    return 0;
  else
    return strlen(line);

}


/**********************************************************************/
/**********************************************************************/


/* get a double number from the keyboard                         */
/* print the existing value and returns this if ENTER is pressed */

double get_double(double old_value)

{
  double x;
  int    valid, i = 0, max = 100;
  char   line[102];
  int    not_empty;

  fflush(NULL);

  do
  {

    printf("Enter a number or press ENTER to accept %lg:  ", old_value);

    not_empty = getline(line, max) - 1;

    if (not_empty)
    {
      valid = sscanf(line,"%lg",&x);
      if (++i > 4)
      {
        printf("\n\nERROR: expecting a double number as input, try again\n\n");
        i = 0;
      }
    }
    else  return(old_value);

  } while(valid != 1);

  return x;

}


/**********************************************************************/
/**********************************************************************/


/* get a int number from the keyboard                           */
/* print the existing value and returns this if ENTER is pressed */

int get_int(int old_value)

{
  double x;
  int    valid, i = 0, max = 100;
  char   line[102];
  int    not_empty;

  fflush(NULL);

  do
  {
 
    printf("Enter a number or press ENTER to accept %ld:  ", old_value);

    not_empty = getline(line, max) - 1;

    if (not_empty)
    {
      valid = sscanf(line,"%lg",&x);
      if (++i > 4)
      {
        printf("\n\nERROR: expecting a double number as input, try again\n\n");
        i = 0;
      }
    }
    else  return(old_value);

  } while(valid != 1);

  return (int)x;

}
