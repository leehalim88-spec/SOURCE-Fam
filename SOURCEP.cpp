//         *******************************************************
//         *                                                     *
//         *                       SOURCE                        *
//         *                                                     *
//         *                     Version 2.0                     *
//         *                                                     *
//         * For Analyzing and Designing Electron or Ion Sources *
//         *                                                     *
//         *  Copyright (c) Munro's Electron Beam Software Ltd   *
//         *                                                     *
//         *                     April  2002                     *
//         *                                                     *
//         *******************************************************


// ======================================================================



// ======================================================================


//                              Program SOURCEP

// For plotting the equipotentials and trajectories in electron or ion source
//               (where the magnetic lens can be included)

// ======================================================================


/**********************************************************************/
/**********************************************************************/


               /* include files */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <ctype.h>
#include "plot.h"


/**********************************************************************/
/**********************************************************************/


#define NEQP 2000  /* maximum permitted number of equipotentials */
#define NELE 200   /* maximum permitted number of electrode blocks */
#define NPOL 200   /* maximum permitted number of polepiece blocks */
#define NCAT 20    /* maximum permitted number of cathode regions */





             /* global structures */

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct array_dimensions
{
  int imax,  jmax,  imm,  jmm,  ijm,  ijmm, jmaxb;
  int imaxl, jmaxl, jmaxl0, imml, jmml, ijml, ijmml;
}
arrd;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct title_data
{
  char titlee[133], titlem[133], keywords[48][26], keyword1[4][29];
  char rootm[31];
}
title;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct parameters_data
{
  double dt, pi;
  int    m, ieqp, iray, sym, axis;
  char   root[31], lmis, units;
  int   it[NCAT+1][3], num;
}
param;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct mesh_data
{
  double *z, *r, *rcz, *rcr;
}
mesh;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct mag_lens_mesh_data
{
  double *z, *r, *rcz, *rcr;
}
meshl;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct electrostatic_gun_data
{
  double  *z, *r, *v, *rcc;
  int    il, jl, ip, jp;

  int    *jaele, *jbele, *iaele, *ibele;
  int    *jadie, *jbdie, *iadie, *ibdie;
  double  vmin1, vmax1, dv1, vmin2, vmax2, dv2, *veqp;
  int    ieqp, iele, idie;
}
ele;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct magnetic_lens_data
{
  int     nsym, ksv, iaxb;
  double  *z, *r, *v;
  double  *z0, *b0, *zax, *b;
  int    il, jl, ip, jp, jl0, jp0, jmaxb;

  int    *jamag, *jbmag, *iamag, *ibmag;
  double  vmin, vmax, dv, *veqp;
  int    ieqp, imag;
  double  zml, at, ani;
}
mag;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct ray_data
{
  double  *zrx;
  int    nstep;
}
ray;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct plot_parameters
{
  double width, height;
  double zcen, rcen, scalez, scaler, zmin, zmax, rmin, rmax;
  double *x, *y;
  int   igt, ihp, ips;
}
plot;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct plot_boundary_parameters
{
  double ya, yb;
}
boun;


/**********************************************************************/
/**********************************************************************/


               /* global file pointers */

FILE*  dat_file;
FILE*  pot_file;
FILE*  eqp_file;
FILE*  ray_file;
FILE*  mldat_file;
FILE*  mlaxb_file;
FILE*  mlpot_file;


/**********************************************************************/
/**********************************************************************/


               /* function prototypes */


/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

void read_data(int argc, char *argv[]);
void write_heading(void);
void open_source_files(int argc, char *argv[]);
FILE* open_one_file(char *root, char *extension, char *mode);
FILE* open_one_file_2(char *root, char *extension, char *mode, int kk);
void set_default_parameters(void);
void set_keywords (void);
void set_keyword1 (void);
void check_spelling_of_keywords (void);
void reset_ctest (char ctest[], char ctest0[], int k);
int  check_keywords (char ctest[], int it1, int it2);
void check_spelling_of_keyword1 (void);
int  check_keyword1 (char ctest[], int it1, int it2);
void read_electrostatic_source_data(void);
void set_source_array_dimensions(void);
int find_line(FILE *fp, char key_word[31], char line[],
              int *line_number, int *it);
int read_line(FILE *unit, double value[]);
void error_message(char s[]);
void allocate_source_memory(void);
int  *new_int_vector( int nl, int nh);
double *new_double_vector( int nl, int nh);
void delete_int_vector( int *p, int nl);
void delete_double_vector( double *p, int nl);
void read_source_title(void);
void read_units(void);
void read_cathode_data(void);
void read_liquid_metal_ion_emission(void);
void read_rotational_symmetry(void);
void read_planar_symmetry(void);
void read_with_axis(void);
void read_without_axis(void);
void check_symmetry_conditions(void);
void read_time_step_factor(void);
void read_magnetic_lens(void);
void read_source_mesh_data(void);
void read_one_table_data(double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit, int imax, int jmax);
void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2);
void set_source_z_and_r_coordinates
     (int m[], int n[], int i, int j, int nrow);
double set_curvature_centre (int i, double rc);
void set_mesh_point_coordinates(double z[], double r[], double za, double ra,
     double zb, double rb, double zc, double rc, double zd, double rd,
     double rcl, double rcr, double rct, double rcb, double rc1, double rc2,
     double ax, int ja, int jb, int ia, int ib, int imm);
void straight_line_or_circle_arc(double *px, double *py, double x1, double y1,
     double x2, double y2, double rc, double t, double slt);
double arctan2(double y, double x);
void compact_coordinate_values(double z[], int ip, int jp, int imm);
void read_electrode_data(void);
void read_source_potentials(void);

void read_magnetic_lens_data(void);
void open_mag_lens_files(void);
void set_mag_lens_array_dimensions(void);
void allocate_mag_lens_memory(void);
void read_magnetic_lens_title(void);
void read_axial_magnetic_fields(void);
void interpolate_flux_densities (double z0[], double b0[],
     int n0, double z[], double b[], int n);
void calculate_cubic_spline_coefficients (double x[], double y[],
     int n, double s[], double a[], double d[]);
void read_magnetic_lens_mesh_data(void);
void set_mag_lens_z_and_r_coordinates(int m[], int n[], int i, int j);
void read_polepiece_data(void);
void read_magnetic_potentials(void);
void set_plotting_arrays(void);

void plot_equipotentials_and_trajectories(void);
void read_electrostatic_equipotentials(void);
void read_magnetic_equipotentials(void);
void plot_config_equip_and_trajectories(void);
void read_plot_data(void);
void set_recommended_value(double *zc, double *rc, double *scale0);
void round_scale( double *scale);
void initialise_graphics(void);
void plot_box(double xmin, double xmax, double ymin, double ymax);
void plot_source_configuration(void);
void plot_quadrilateral(int ia, int ib, int ja, int jb, int n);
void plot_line(double x[], double y[], int n1, int n2);
void plot_ml_configuration(void);
void plot_electrostatic_equipotentials(void);
void plot_magnetic_equipotentials(void);
void plot_axial_flux_density_curve(void);
void plot_trajectories(void);
void read_and_plot_ray(int *recl, int is, int ie);
void direct_access_read(FILE *fp, int offset, double a[], int is, int ie);
void write_scale_value(void);
double real_close_to_a_factor_of_integer(double x);
void write_title(void);
int read_key(int old_value);
int getline(char *line, int max);
double get_double(double old_value);


/**********************************************************************/
/**********************************************************************/


              /* main function */

int main(int argc, char *argv[])

{
  read_data(argc, argv);

  plot_equipotentials_and_trajectories();

  return(0);

}


/**********************************************************************/
/**********************************************************************/


             /* Step 1 - Read the Data */


void read_data(int argc, char *argv[])

{
  write_heading();

  open_source_files(argc, argv);

  set_default_parameters();

  set_keywords ();

  set_keyword1 ();

  check_spelling_of_keywords ();

  if (param.ieqp) check_spelling_of_keyword1 ();

  read_electrostatic_source_data();

  read_magnetic_lens_data();

  set_plotting_arrays();

}


/**********************************************************************/
/**********************************************************************/


void write_heading(void)

{
  printf("\n\n");

  printf( "     ******************************************************************\n");
  printf( "     *                                                                *\n");
  printf( "     *                          SOURCE V2.0                           *\n");
  printf( "     *                                                                *\n");
  printf( "     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf( "     *                                                                *\n");
  printf( "     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *\n");
  printf( "     *                                                                *\n");
  printf( "     ******************************************************************\n");

  printf("\n\n");

  printf("      Program SOURCEP   For Plotting Equipotentials and Trajectories\n");
  printf("      ---------------   --------------------------------------------\n");
  printf("                        in Electron or Ion Sources\n");
  printf("                        --------------------------\n");

  printf("\n\n");

}


/**********************************************************************/
/**********************************************************************/


void open_source_files(int argc, char *argv[])

{

  if (argc > 1)
    strcpy (param.root, argv[1]);
  else
  {
    printf ("\nEnter Electron Source (or Lens) Root Filename:   ");
    gets(param.root);
  }

  printf("\nOpening files:\n");

  dat_file = open_one_file( param.root, "dat", "r");
  pot_file = open_one_file( param.root, "pot", "r");
  eqp_file = open_one_file_2( param.root, "eqp", "r", 1);
  ray_file = open_one_file_2( param.root, "ray", "rb", 2);

  /* set the default name of title as root filename */

  strcpy (title.titlee, param.root);

}


/**********************************************************************/
/**********************************************************************/


FILE* open_one_file(char *root, char *extension, char *mode)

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
    return(0);
  }

}


/**********************************************************************/
/**********************************************************************/


FILE* open_one_file_2(char *root, char *extension, char *mode, int kk)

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
    if (kk == 1) param.ieqp = 1;
    else         param.iray = 1;
    printf("     %s    (%6s) \n", filename, io);
    return fp;
  }
  else
  {
    if (kk == 1) param.ieqp = ele.ieqp = mag.ieqp = 0;
    else         param.iray = 0;
    return (0);
  }

}


/**********************************************************************/
/**********************************************************************/


void set_default_parameters(void)

{
  param.m     = 0;      /* integer specifying mag-lens (0 = none) */
  param.units = 'm';    /* char specifying the basic units */
  param.sym   = 1;      /* integer specifying rotational symmetry = 1 */
  param.axis  = 1;       /* integer specifying symmetry axis = 1 */
  param.dt    = 0.33;   /* time step control factor */
  mag.zml     = 0.0;    /* displacement of mag lens */
  mag.at      = 0.0;    /* excitation of mag lens   */
  mag.iaxb    = 0;      /* axial magnetic flux densities (0 = off) */

  param.pi    = 4.*atan(1.0);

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


void set_keyword1 (void)

{
  strcpy( title.keyword1[1],  "electrostatic equipotentials");
  strcpy( title.keyword1[2],  "magnetic equipotentials");
  strcpy( title.keyword1[3],  "magnetic flux values");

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
    icheck = check_keywords (ctest, 1, 47);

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


int check_keywords (char ctest[], int it1, int it2)

{
  int  i, k = 0, length;

  /* loop for each keyword and compare with ctest */

  for (i = it1; i <= it2; ++i)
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


/**********************************************************************/
/**********************************************************************/


void check_spelling_of_keyword1 (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck, key;

  while (fgets (ctest0, 132, eqp_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keyword1 (ctest, 1, 3);

    if (strlen(ctest) == 0) continue;

    key = toupper ((int)ctest[0]);
    if (key < 65 || key > 90)  continue;

    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .eqp file\n",line);
      exit(1);
    }
  }

  rewind (eqp_file);

}


/**********************************************************************/
/**********************************************************************/


int check_keyword1 (char ctest[], int it1, int it2)

{
  int  i, k = 0, length;

  /* loop for each keyword */

  for (i = it1; i <= it2; ++i)
  {
    length = strlen(title.keyword1[i]);
    if (!strncmp(ctest, title.keyword1[i], length))
    {
      k = i;
      break;
    }
  }

  return k;

}


/**********************************************************************/
/**********************************************************************/


void read_electrostatic_source_data(void)

{
  set_source_array_dimensions();

  allocate_source_memory();

  printf("\nReading Data\n");

  read_source_title();

  read_units();

  read_rotational_symmetry();

  read_planar_symmetry();

  read_with_axis();

  read_without_axis();

  check_symmetry_conditions();

  read_time_step_factor();

  read_cathode_data();

  read_liquid_metal_ion_emission();

  read_magnetic_lens();

  read_source_mesh_data();

  read_electrode_data();

  read_source_potentials();

}


/*********************************************************************/
/*********************************************************************/


/* set_source_array_dimensions for setting the array dimensions */
/* from input data file dat_file                                */

void set_source_array_dimensions (void)

{
  int   nvalues, line_number = 0;
  double value[250];
  int    it, ifound;
  char   line[133];

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &line_number, &it);
  if (ifound == 0) error_message ("Keyword <<Mesh>> has not been specified");

  /*  read maximum mesh line number jmax in z direction  */

  nvalues   = read_line (dat_file, value);
  arrd.jmax = (int)value[nvalues];

  /*  read maximum mesh line number imax in r direction  */

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;
    arrd.imax = (int)value[1];
  }

  rewind (dat_file);

  /*  set some relevant array dimensions  */

  arrd.imm  = 2*arrd.imax - 1; /* maximum mesh point number in r direction */
  arrd.jmm  = 2*arrd.jmax - 1; /* maximun mesh point number in z direction */
  arrd.ijm  = arrd.imax*arrd.jmax; /* maximum total mesh line number */
  arrd.ijmm = arrd.imm*arrd.jmm;   /* maximum total mesh point number */

}


/**********************************************************************/
/**********************************************************************/


int find_line(FILE *fp, char key_word[31], char line[], int *line_number, int *it)

{
  int  i, ifound = 0, length, ispace = 0;
  char word[133];

  length = strlen(key_word);

  if (length > 30)  error_message ("key word too long");
  else  *it = length;

  while (fgets (line, 132, fp) != NULL)
  {
    *line_number += 1;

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

  if (ifound)  return (1);
  else         return (0);

}


/**********************************************************************/
/**********************************************************************/


/* read_line for reading the next line of data

    inputs:   unit = unit number

    outputs:  value[1...nvalues] = data values read
              return value       = number of data values read
*/


int read_line(FILE *unit, double value[])

{
  char a[250];
  int nvalues, nindex, k, nread;
  int  nc;

  /* read next line of data from unit into array a */

  fgets (a, 250, unit);

  /* read data values into (value[k], k = 1, nvalues) */

  nvalues = 0;
  nindex  = 0;
  for (k = 1; k < 250; ++k)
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


/* error_message for writing an error message and terminating the program */


void  error_message(char s[])

{
  printf ("\nError - ");
  printf (s);
  printf ("\n");
  exit (1);

}


/*********************************************************************/
/*********************************************************************/


/* allocate_source_memory for allocating memory dynamically for source arrays */

void allocate_source_memory(void)

{

  printf ("\nAllocating memory for arrays\n");

  /* arrays related to the electrostatic source */

  mesh.z   = new_double_vector (0, arrd.ijm+1);
  mesh.r   = new_double_vector (0, arrd.ijm+1);
  mesh.rcz = new_double_vector (0, arrd.ijm+1);
  mesh.rcr = new_double_vector (0, arrd.ijm+1);

  ele.z    = new_double_vector (0, arrd.ijmm+1);
  ele.r    = new_double_vector (0, arrd.ijmm+1);
  ele.v    = new_double_vector (0, arrd.ijmm+1);
  ele.rcc  = new_double_vector (0, arrd.imm+1);

  ele.jaele = new_int_vector (0, NELE+1);
  ele.jbele = new_int_vector (0, NELE+1);
  ele.iaele = new_int_vector (0, NELE+1);
  ele.ibele = new_int_vector (0, NELE+1);

  ele.jadie = new_int_vector (0, NELE+1);
  ele.jbdie = new_int_vector (0, NELE+1);
  ele.iadie = new_int_vector (0, NELE+1);
  ele.ibdie = new_int_vector (0, NELE+1);

  ele.veqp  = new_double_vector (0, NEQP+1);

}


/*********************************************************************/
/*********************************************************************/


int *new_int_vector( int nl, int nh)
{
  int *p;

  p = (int *)malloc( (nh-nl+1)*sizeof(int) );
  if (p == NULL)
  {
    printf("Out of memory while setting new int vector\n");
    exit(1);
  }

  return p-nl;
}


/*********************************************************************/
/*********************************************************************/


void delete_int_vector( int *p, int nl)
{
  free( (void *)(p+nl) );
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


void read_source_title(void)

{
  int  i, i1, it, ifound, length;
  char line[133];
  int line_number = 0;

  /* find a line starting with "title" */

  ifound = find_line(dat_file, "title", line, &line_number, &it);

  if (ifound)
  {
    length = strlen(line);

    /* fing first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    title.titlee[i-i1] = line[i];
    title.titlee[length-i1+1] = '\n';
  }

}


/**********************************************************************/
/**********************************************************************/


/* read_units for reading the basic unit is millimetres or microns */

void read_units(void)

{
  int  i, i1, it, ifound, ifound1 = 0, length;
  char line[133], term[8];
  int line_number = 0;

  /* find a line starting with "units" */

  ifound = find_line(dat_file, "units", line, &line_number, &it);
  if (ifound == 0)
  {
    rewind (dat_file);
    ifound1 = find_line(dat_file, "unit", line, &line_number, &it);
  }

  if (ifound || ifound1)
  {
    length = strlen(line);

    /* find first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    if (strncmp(term, "mm", 2) == 0)  param.units = 'm';
    else if (strncmp(term, "micron", 6) == 0)  param.units = 'u';
    else error_message ("UNITS can only be specifies as mm or microns");

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


void read_cathode_data(void)

{
  int   i, i1, it, it0, ifound, ifound0,  nindex0, nread;
  int  num = 0, ln0, l, l0 = 1, ic0, n, nvalues, line_number = 0,
        ic1[NCAT+1], ic2[NCAT+1], icx[NCAT+1], n0[NCAT+1];
  char  line[133];
  double value[50];
  /* find a line starting with "cathode" */

  ifound = find_line(dat_file, "cathode", line, &line_number, &it);

  if (ifound)
  {
    do
    {

      /* find a line starting with "region"                              */

      ifound0 = find_line(dat_file, "region", line, &line_number, &it0);

      nindex0 = 0;
      nvalues = 0;
      if (ifound0)
      {
        ++num;
        if (num > NCAT) error_message("Too many cathode regions");

        ln0 = line_number;

        if (num == 1)
        {
          ic1[1] = 1;
          ic2[1] = arrd.imax;
        }

        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf (line+it0+nindex0, "%lg%n", &value[i], &i1);
          if (nread < 1) break;
          nindex0 += i1;
          ++nvalues;
        }

        if (nvalues == 2)
        {
          ic1[num] = (int)value[1];
          ic2[num] = (int)value[2];
        }

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;
      }
    }
    while (ifound0);
  }
  /* when num > 0, rearrange the region according to the mesh number order */

  if (num > 0)
  {
    param.num = num;

    for (n = 1; n <= num; ++n) icx[n] = ic2[n];

    for (n = 1; n <= num; ++n)
    {
      ic0 = 0;
      for (l = 1; l <= num; ++l)
      if (ic0 < icx[l])
      {
        ic0  = icx[l];
        l0 = l;
      }

      n0[n]  = l0;
      icx[l0] = 0;
    }

    for (n = 1; n <= num; ++n)
    {
      param.it[n][1] = ic1[n0[n]];
      param.it[n][2] = ic2[n0[n]];
    }
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_liquid_metal_ion_emission for reading the parameters of lmis */

void read_liquid_metal_ion_emission(void)

{
  int    it, ifound;
  char   line[133];
  int   line_number = 0;

  /* find a line starting with "liquid metal ion emission" */

  param.lmis = 'n';
  ifound = find_line
           (dat_file, "liquid metal ion emission", line, &line_number, &it);

  if (ifound)  param.lmis = 'y';

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_rotational_symmetry for reading if this is a rotational symmetric system */
/* the default vaule was rotational symmetry                                     */

void read_rotational_symmetry(void)

{
  int  it, ifound ;
  char line[133];
  int line_number = 0;

  /* find a line starting with "rotational symmetry" */

  ifound = find_line(dat_file, "rotational symmetry", line, &line_number, &it);

  if (ifound)  param.sym = 1;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_planar_symmetry for reading if this is a planar symmetric system */
/* the default vaule was rotational symmetry                             */

void read_planar_symmetry(void)

{
  int  it, ifound ;
  char line[133];
  int line_number = 0;

  /* find a line starting with "planar symmetry" */

  ifound = find_line(dat_file, "planar symmetry", line, &line_number, &it);

  if (ifound)  param.sym = 0;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_with_axis for reading if a system with a symmetry axis */
/* the default value was with axis                             */

void read_with_axis(void)

{
  int  it, ifound ;
  char line[133];
  int line_number = 0;

  /* find a line starting with "with axis" */

  ifound = find_line(dat_file, "with axis", line, &line_number, &it);

  if (ifound)  param.axis = 1;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_without_axis for reading if a system without a symmetry axis */
/* the default value was with axis                                   */

void read_without_axis(void)

{
  int  it, ifound ;
  char line[133];
  int line_number = 0;

  /* find a line starting with "without axis" */

  ifound = find_line(dat_file, "without axis", line, &line_number, &it);

  if (ifound)  param.axis = 0;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/*
  check_symmetry_conditions() checks that a valid combination of symmetry
  conditions have been specified. The following combinations are permitted:

     (1)  rotational symmetry, with axis
     (2)  planar symmetry, with axis
     (3)  planar symmetry, without axis.
*/


void check_symmetry_conditions()
{
  if ( param.sym == 1  &&  param.axis == 1)  return;
  if ( param.sym == 0  &&  param.axis == 1)  return;
  if ( param.sym == 0  &&  param.axis == 0)  return;

  error_message("\"Without axis\" not permitted with \"Rotational symmetry\"");
}


/**********************************************************************/
/**********************************************************************/


/* read_time_step_factor for reading the time step control factor */
/* in computing the trajectories                                  */

void read_time_step_factor(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  double value[3];
  int line_number = 0, nvalues = 0;

  /* find a line starting with "time step factor" */

  ifound = find_line(dat_file, "time step factor", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if (nvalues < 1)
    error_message("TIME STEP FACTOR should be specified by one parameter");

    param.dt = (double)value[1];
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_magnetic_lens for reading if the magnetic lens exists */
/* and if it does set displacement and excitation of mag lens */

void read_magnetic_lens(void)

{
  int    i, i1, it, it1, it2, it3, ifound, ifound1, ifound2, ifound3,
         nindex1, nindex2, nread, length, istart, iend;
  char   line[133];
  int   line_number = 0, ln0, nvalues;
  double value[50];

  /* find a line starting with "magnetic lens " */

  ifound = find_line(dat_file, "magnetic lens", line, &line_number, &it);

  if (ifound)
  {
    param.m = 1;

    length = strlen(line);
    for (i = 1; i <= length; ++i)
    if (isalpha(line[i]))
    {
      i1 = i + 14;
      break;
    }

    if (length > i1 + 1)
    {
      for (i = length; i > i1; --i)
      {
        iend = i;
        if (isalpha(line[i]) || isdigit(line[i])) break;
      }

      for (i = iend; i > i1; --i)
      {
        istart = i;
        if (isspace(line[i]))
        {
          ++istart;
          break;
        }
      }
      strcpy (title.rootm, line+istart);
      title.rootm[iend-istart+1] = '\0';
    }
    else title.rootm[0] = '\0';

    /* initialise zml and at */

    mag.zml = 0.0;
    mag.at  = 0.0;

    ln0 = line_number;

    /* find a line starting with "position" */

    ifound1 = find_line(dat_file, "position", line, &line_number, &it1);

    nindex1 = 0;
    nvalues = 0;
    if (ifound1)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it1+nindex1, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex1 += i1;
        ++nvalues;
      }

      if (nvalues != 1)
      error_message("POSITION should be specified by one value");

      mag.zml = (param.units == 'u')
              ? 1.e-6*(double)value[1] : 1.e-3*(double)value[1];
    }

    /* find a line starting with "excitation" */

    rewind (dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line (dat_file, value);
    line_number = ln0;

    ifound2 = find_line(dat_file, "excitation", line, &line_number, &it2);

    nindex2 = 0;
    nvalues = 0;
    if (ifound2)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it2+nindex2, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex2 += i1;
        ++nvalues;
      }

      if (nvalues != 1)
        error_message("EXCITATION should be specified by one value");

      mag.at  = (double)value[1];
    }

    /* find a line starting with "axial flux densities" */
    /* the default value was iaxb = 0                   */

    rewind (dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line (dat_file, value);
    line_number = ln0;

    ifound3 = find_line(dat_file, "axial flux densities", line, &line_number, &it3);

    if (ifound3) mag.iaxb = 1;

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_source_mesh_data for reading the source mesh data from dat_file */

/* ncolumn = number of columns in mesh data table       */
/* nrow    = number of rows    in mesh data talbe       */
/* z[]     = z coordinates at each mesh point           */
/* r[]     = r coordinates at each mesh point           */
/* il      = number of mesh lines in r direction        */
/* jl      = number of mesh lines in z direction        */
/* ip      = number of mesh points in r direction       */
/* jp      = number of mesh points in z direction       */
/* m[]     = principal mesh line numbers in z direction */
/* n[]     = principal mesh line numbers in r direction */


void read_source_mesh_data(void)

{
  int   ncolumn, nrow, ncolumn2, nrow2, i, j, k, ipjp, iaxis, i1, i2, ii;
  int   *m, *n, *m2, *n2, line_number = 0, ncur;
  double rc, zc0, zc, signrc, zcat;
  int    ifound, it;
  char   line[133];

  m  = new_int_vector (0, arrd.jmax+1);
  n  = new_int_vector (0, arrd.imax+1);
  m2 = new_int_vector (0, arrd.jmax+1);
  n2 = new_int_vector (0, arrd.imax+1);

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &line_number, &it);

  if (!ifound)  error_message("cannot find MESH as the beginning of FE mesh tables");

  /* read mesh.z[] = z-coordinates at principal mesh points */

  read_one_table_data (mesh.z,  m,  n,  &ncolumn,  &nrow, dat_file,
                       arrd.imax, arrd.jmax);

  /* read mesh.r[] = r-coordinates at principal mesh points */

  read_one_table_data (mesh.r, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data (mesh.rcz, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data (mesh.rcr, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* check and reset values of mesh.z and mesh.r near the axis, */
  /* when rcz near the axis != 0                                */

  for (j = 1; j <= ncolumn; ++j)
  {
    iaxis = (j-1)*arrd.imax + nrow;
    rc    = mesh.rcz[iaxis-1];   /* radius of curvature */
    if (rc != 0.0)
    {
      if (j == 1) zc0  = mesh.z[iaxis] - rc; /* z position of radius of curvature */
      signrc = (rc > 0.0) ? 1.0 : -1.0;

      /* reset z and r coordinates on one principal line above the axis */
      /* to make sure this point is exactly on the circle               */

      zc = mesh.z[iaxis] - rc; /* z position of radius of curvature */

      if (fabs(zc-zc0) < 0.05*fabs(rc))
      {
        if (mesh.r[iaxis-1] > fabs(rc)) mesh.r[iaxis-1] = fabs(rc);
        mesh.z[iaxis-1] = zc0 + sqrt(rc*rc - mesh.r[iaxis-1]*mesh.r[iaxis-1])
                        * signrc;
      }
    }
  }

  /* set number of finite elements in z and r directions */

  ele.il = n[nrow]    - 1;
  ele.jl = m[ncolumn] - 1;

  if (ele.il > arrd.imax)
     error_message ("Too many mesh lines in r direction");
  if (ele.jl > arrd.jmax)
     error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  ele.ip = 2*ele.il + 1;
  ele.jp = 2*ele.jl + 1;

  /* set ncur for the row number inside emission area */

  if ( param.lmis == 'n')
  {
    ncur = nrow;
    zcat = -1.e6;
    for (k = 1; k <= param.num; ++k)
    for (i = 1; i <= nrow; ++i)
    if (n[i] >= param.it[k][1] && n[i] <= param.it[k][2])
    {
      if (mesh.rcz[i] > 0.0 && zcat < mesh.z[i])
      {
        zcat = mesh.z[i];
        ncur = i+1;
      }
    }
  }
  else ncur = nrow;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
    set_source_z_and_r_coordinates ( m, n, i, j, ncur);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (ele.z, ele.ip, ele.jp, arrd.imm);
  compact_coordinate_values (ele.r, ele.ip, ele.jp, arrd.imm);

  /* set r coordinates at the axis exactly to zero */

  ipjp = ele.ip * ele.jp;
  for (i = ele.ip; i <= ipjp; i += ele.ip)  ele.r[i] = 0.0;

  /* set ele.rcc = radii of curvature at each mesh point on cathode surface */

  for (i = 1; i < nrow; ++i)
  {
    i1 = 2*n[i] - 1;
    i2 = 2*n[i+1] - 1;
    for (ii = i1; ii < i2; ++ii)  ele.rcc[ii] = mesh.rcz[i];
  }
  ele.rcc[ele.ip] = mesh.rcz[nrow-1];

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

}


/**********************************************************************/
/**********************************************************************/


/* read_one_table_data for reading the mesh data in one table     */
/* aux[]    = array of data values in the table                   */
/* m[]      = array of principal mesh line numbers in z direction */
/* n[]      = array of principal mesh line numbers in r direction */
/* *ncolumn = number of columns in mesh data table                */
/* *nrow    = number of rows    in mesh data talbe                */
/* unit     = unit number                                         */


void read_one_table_data(double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit, int imax, int jmax)

{
  int   nvalues, j;
  double *value;

  value = new_double_vector (0, jmax+1);

  /* read mesh line numbers in z direction */
  /* (nvalues = number of columns of data) */

  nvalues = read_line (unit, value);

  /* check nvalues has a suitable value */

  if (nvalues < 2)
     error_message ("Too few principal mesh lines in z direction");

  if (nvalues > jmax)
     error_message ("Too many principal mesh lines in z direction");

  /* store number of columns and mesh line numbers in z-direction */

  *ncolumn = nvalues;

  for (j = 1; j <= *ncolumn; ++j) m[j] = (int)value[j];

  /* read  n[]   = principal mesh line numbers in the r direction */
  /*       *nrow = number of rows in mesh data table              */
  /*       aux[] = coordinates at principal mesh points           */

  *nrow = 0;

  while(1)
  {
    nvalues = read_line (unit, value);

    if (nvalues == 0) break;

    if (nvalues != *ncolumn+1)
       error_message("Wrong number of coordinates in data table");

    if (++*nrow > imax)
      error_message ("Too many rows of coordinates in data table");

    n[*nrow] = (int)value[1];

    /* coords converted to metres */

    for (j = 1; j <= *ncolumn; ++j)
    if (param.units == 'u')
        aux[(j-1)*imax + *nrow] = 1.e-6 * value[j+1];
    else
        aux[(j-1)*imax + *nrow] = 1.e-3 * value[j+1];
  }

  delete_double_vector (value, 0);

}


/**********************************************************************/
/**********************************************************************/


/* check_principal_mesh_numbers for checking if the principal numbers */
/* are exactly same in two tables                                     */


void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2)

{
  int i;

  if (ncolumn2 != ncolumn)
  error_message ("different column numbers in two input data tables");

  if (nrow2 != nrow)
  error_message ("different row numbers in two input data tables");

  for (i = 1; i <=ncolumn; ++i)
  if (m2[i] != m[i])
  error_message ("different principal mesh numbers in two input data tables");

  for (i = 1; i <=nrow; ++i)
  if (n2[i] != n[i])
  error_message ("different principal mesh numbers in two input data tables");

}


/**********************************************************************/
/**********************************************************************/


/* set_source_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                    */
/* m[]     = principal mesh line numbers in z direction           */
/* n[]     = principal mesh line numbers in r direction           */


void set_source_z_and_r_coordinates
     (int m[], int n[], int i, int j, int nrow)

{
  int   ia, ib, ja, jb, iaxis, iaa, iba, iab, ibb;
  double fjba, rc1, rc2, ax, z10, z20;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;


  /* set mesh point numbers (ia, ib, ja, jb) on four edges of the block */

  ia   = 2*n[i-1] - 1;  /* mesh point number i on upper edge */
  ib   = 2*n[i]   - 1;  /* mesh point number i on lower edge */
  ja   = 2*m[j-1] - 1;  /* mesh point number j on  left edge */
  jb   = 2*m[j]   - 1;  /* mesh point number j on right edge */

  /* if the the radii of curvature near the axis are both positive   */
  /* and concentric, set the factor ax for exponential interpolation */

  iaxis = (j-2)*arrd.imax + nrow;
  rc1   = mesh.rcz[iaxis-1];
  rc2   = mesh.rcz[arrd.imax+iaxis-1];
  fjba  = 1.0 / (double)(jb-ja);
  ax    = 0.0;
  if (rc1 > 0.0 && rc2 > 0.0)
  {
    z10 = set_curvature_centre (iaxis-1, rc1);
    z20 = set_curvature_centre (arrd.imax+iaxis-1, rc2);
    if (fabs(z10-z20) < 0.001*rc2)  ax = pow( (rc2/rc1), fjba);
  }

  /* set z and r coordinates at four vertices of the block */

  iaa  = (j-2)*arrd.imax + i-1;  /* index number for upper left vertex */
  iba  = (j-2)*arrd.imax + i;    /* index number for lower left vertex */
  iab  = (j-1)*arrd.imax + i-1;  /* index number for upper right vertex */
  ibb  = (j-1)*arrd.imax + i;    /* index number for lower right vertex */

  zaa = mesh.z[iaa];
  zba = mesh.z[iba];
  zab = mesh.z[iab];
  zbb = mesh.z[ibb];

  raa = mesh.r[iaa];
  rba = mesh.r[iba];
  rab = mesh.r[iab];
  rbb = mesh.r[ibb];

  /* set radii of curvature at four sides of the block */

  rcl = mesh.rcz[iaa];  /* radius of curvature on  left edge */
  rcr = mesh.rcz[iab];  /* radius of curvature on right edge */

  rct = mesh.rcr[iaa];  /* radius of curvature on upper edge */
  rcb = mesh.rcr[iba];  /* radius of curvature on lower edge */

  /* set z and r coordinates of mesh points in the block */
  /* using Coons patch                                   */

  set_mesh_point_coordinates (ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, arrd.imm);

}


/**********************************************************************/
/**********************************************************************/


double set_curvature_centre (int i, double rc)

{
  double z1, r1, z2, r2, z0, z21, r21, h, b, al, zx;

  z2  = mesh.z[i];
  r2  = mesh.r[i];
  z1  = mesh.z[i+1];
  r1  = mesh.r[i+1];
  z0  = 0.5*(z1+z2);
  z21 = z2 - z1;
  r21 = r2 - r1;
  h   = 0.5*sqrt(z21*z21+r21*r21);
  b   = (fabs(rc) >= h) ? sqrt(rc*rc-h*h) : 0.0;
  al  = fabs(atan2(z21, r21));
  zx  = z0 - b*cos(al);

  return zx;

}


/**********************************************************************/
/**********************************************************************/


/* set_mesh_point_coordinates for setting z and r coordinates         */
/* inside the block using Coons patch                                 */
/* a, b, c, d are lower-left, upper-left, lower-right and upper-right */
/* vertices respectively                                              */
/* rcl, rcr, rct, rcb are radii of curvature for left, right, upper   */
/* and lower boundaries respectively                                  */
/* rc1, rc2 are radii of curvature for left and right boundaries near */
/* the axis                                                           */
/* ax is the exponential factor                                       */


void set_mesh_point_coordinates(double z[], double r[], double za, double ra,
     double zb, double rb, double zc, double rc, double zd, double rd,
     double rcl, double rcr, double rct, double rcb, double rc1, double rc2,
     double ax, int ja, int jb, int ia, int ib, int imm)

{
  int   i, j;
  double fjba, fiba, rc21, rx, u, v;
  double p1x,  p2x,  p3x,  p4x,  p1y,  p2y,  p3y,  p4y;
  double p1x0, p1x1, p3x0, p3x1, p1y0, p1y1, p3y0, p3y1;

  /* set fjba and fiba */

  fjba = (double)(jb - ja);
  fiba = (double)(ib - ia);

  /* loops for each mesh point inside the block        */
  /* calculate the z and r coordinates and store them  */

  /* p1(t), p2(t), p3(t), p4(t) (t = 0 - 1) are Coons patch functions        */
  /* p10, p11, p30, p31 are the Coons patch function values at four vertices */

  straight_line_or_circle_arc (&p1x0, &p1y0, za, ra, zc, rc, rcb, 0.0, -1.0);
  straight_line_or_circle_arc (&p1x1, &p1y1, za, ra, zc, rc, rcb, 1.0, -1.0);
  straight_line_or_circle_arc (&p3x0, &p3y0, zb, rb, zd, rd, rct, 0.0, -1.0);
  straight_line_or_circle_arc (&p3x1, &p3y1, zb, rb, zd, rd, rct, 1.0, -1.0);

  rc21 = rc2 - rc1;
  for (j = ja; j <= jb; ++j)
  {
     if (ax == 0.0)  u  = (double)(j-ja)/fjba;
     else
     {
       rx = (j-ja == 2*((j-ja)/2)) ? rc1*pow(ax, (double)(j-ja))
          : 0.5*rc1*(pow(ax, (double)(j-ja-1))+pow(ax, (double)(j-ja+1)));
       u  = (rx-rc1)/rc21;
     }
     straight_line_or_circle_arc (&p1x, &p1y, za, ra, zc, rc, rcb, u, -1.0);
     straight_line_or_circle_arc (&p3x, &p3y, zb, rb, zd, rd, rct, u, -1.0);

     for ( i = ia; i <= ib; ++i)
     {
       v  = 1.0 - (double)(i-ia)/fiba;
       straight_line_or_circle_arc (&p2x, &p2y, za, ra, zb, rb, rcl, v, 1.0);
       straight_line_or_circle_arc (&p4x, &p4y, zc, rc, zd, rd, rcr, v, 1.0);
       z[(j-1)*imm+i] = (1.0-v)*p1x + (1.0-u)*p2x + v*p3x + u*p4x
                      - (1.0-u)*(1.0-v)*p1x0 - u*(1-v)*p1x1
                      - (1.0-u)*v*p3x0 - u*v*p3x1;
       r[(j-1)*imm+i] = (1.0-v)*p1y + (1.0-u)*p2y + v*p3y + u*p4y
                      - (1.0-u)*(1.0-v)*p1y0 - u*(1-v)*p1y1
                      - (1.0-u)*v*p3y0 - u*v*p3y1;
      }
  }

}


/**********************************************************************/
/**********************************************************************/


/* straight_line_or_circle_arc for setting the x and y values */
/* for either a straight line or a circle arc                 */


void straight_line_or_circle_arc(double *px, double *py, double x1, double y1,
     double x2, double y2, double rc, double t, double slt)

{
  double xm, ym, dx, dy, ds, s0, xc, yc, theta1, theta2, theta, pi, signrc;

  /* for the straight line (rc == 0) */

  if (rc == 0.0)
  {
    *px = x1 + (x2-x1)*t;
    *py = y1 + (y2-y1)*t;
  }

  /* for the cirvle arc (rc != 0) */
  else
  {
    pi = 4.0 * atan(1.0);
    signrc   = (rc > 0.0) ? 1.0 : -1.0;
    xm       = 0.5*(x1+x2);
    ym       = 0.5*(y1+y2);
    dx       = x2 - x1;
    dy       = y2 - y1;
    ds       = sqrt(dx*dx + dy*dy);
    s0       = rc*rc - 0.25*ds*ds;
    if (s0 < 0.0)  error_message ("Radius of curvature too small");
    else  s0 = sqrt(s0);
    xc       = xm - signrc*slt*s0*dy/ds;  /* z position of curvatuve centre */
    yc       = ym + signrc*slt*s0*dx/ds;  /* r position of curvatuve centre */
    theta1   = atan2(y1-yc, x1-xc);  /* angle with z-axis at one end of arc */
    theta2   = atan2(y2-yc, x2-xc);  /* angle with z-axis at another end of arc */

    if (fabs(theta2-theta1) > 1.01*pi)
    {
      if (theta1 < 0.0) theta1 += 2.*pi;
      if (theta2 < 0.0) theta2 += 2.*pi;
    }
    else if (fabs(theta2-theta1) >= 0.99*pi)
    {
      if (slt > 0.0)
      {
        if (rc > 0.0 && theta1 > 0.0) theta1 -= 2.0*pi;
        if (rc < 0.0 && theta1 < 0.0) theta1 += 2.0*pi;
      }
      if (slt < 0.0)
      {
        if (rc > 0.0 && theta1 < 0.0) theta1 += 2.0*pi;
        if (rc < 0.0 && theta1 > 0.0) theta1 -= 2.0*pi;
      }
    }

    theta  = theta1 + (theta2-theta1)*t;
    *px    = xc + fabs(rc)*cos(theta);
    *py    = yc + fabs(rc)*sin(theta);
  }

}


/**********************************************************************/
/**********************************************************************/


double arctan2(double y, double x)

{
  double t;

  if (y == 0.0 && x == 0.0)  t = 0.0;
  else if (y == 0.0)  t = (x > 0.0) ? 0.0 : param.pi;
       else  t = atan2(y, x);

  return t;

}


/**********************************************************************/
/**********************************************************************/


/* compact_coordinate_values for compacting coordinate values in array z[] */


void compact_coordinate_values(double z[], int ip, int jp, int imm)

{
  int i, j, k, l;

  /*  compact values from z[imm*jmm] into z[ip*jp]  */

  k = 0;
  for (j = 1; j <= jp; ++j)
  {
    l = (j-1)*imm;
    for (i = 1; i <= ip; ++i)  z[++k] = z[++l];
  }

}


/**********************************************************************/
/**********************************************************************/


void read_electrode_data(void)

{
  int   nvalues;
  double value[50];


  /* read each line specifying the electrode data */

  ele.iele = 0;

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in electrode data");
    ++ele.iele;
    ele.jaele[ele.iele] = (int)value[1];
    ele.jbele[ele.iele] = (int)value[2];
    ele.iaele[ele.iele] = (int)value[3];
    ele.ibele[ele.iele] = (int)value[4];
  }

  /*  read positions of dielectrics  */

  ele.idie = 0;

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in electrode data");
    ++ele.idie;
    ele.jadie[ele.idie] = (int)value[1];
    ele.jbdie[ele.idie] = (int)value[2];
    ele.iadie[ele.idie] = (int)value[3];
    ele.ibdie[ele.idie] = (int)value[4];
  }

}


/**********************************************************************/
/**********************************************************************/


void read_source_potentials(void)

{
  int   i, j, k, j5, ja, jb, jc;
  double value[50];

  /* skip over four lines on mlpot_file */

  read_line (pot_file, value);
  read_line (pot_file, value);
  read_line (pot_file, value);
  read_line (pot_file, value);

  /* set j5 = first integer equal to or greater than mag.jp  */
  /*          which is an exact multiple of 5                 */

  j5 = ((ele.jp+4)/5) *5;

  /* loop for reading values of mag.v in groups of 5 */

  for (jc = 5; jc <= j5; jc += 5)
  {

    /* set range of values of j which are to be read */

    ja = jc - 4;
    jb = jc;
    if (jb > ele.jp) jb = ele.jp;

    read_line (pot_file, value);

    /* read scalar potential values mag.v for each value of i */

    for (i = 1; i <= ele.ip; ++i)
    {
      read_line (pot_file, value);
      k = 1;
      for (j = ja; j <= jb; ++j) ele.v[(j-1)*ele.ip+i] = value[++k];
    }
    read_line (pot_file, value);
  }
  read_line (pot_file, value);

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_lens_data(void)
{
  if (param.m == 1)
  {
    open_mag_lens_files();

    set_mag_lens_array_dimensions();

    allocate_mag_lens_memory();

    read_magnetic_lens_title();

    if (mag.iaxb)  read_axial_magnetic_fields();

    else
    {
      read_magnetic_lens_mesh_data();

      read_polepiece_data();

      read_magnetic_potentials();
    }
  }

}


/**********************************************************************/
/**********************************************************************/


void open_mag_lens_files(void)

{

  if (title.rootm[0] == '\0')
  {
    printf ("\nEnter Magnetic Lens Root Filename:     ");
    gets(title.rootm);
  }

  printf("\nOpening files:\n\n");

  if (mag.iaxb)
    mlaxb_file = open_one_file (title.rootm, "axb", "r");
  else
  {
    mldat_file = open_one_file (title.rootm, "dat", "r");
    mlpot_file = open_one_file (title.rootm, "pot", "r");
  }

}


/*********************************************************************/
/*********************************************************************/


/* set_mag_lens_array_dimensions for setting the array dimensions */
/* from input data file mldat_file                                */

void set_mag_lens_array_dimensions (void)

{
  int   nvalues, i;
  char   line[133], term[11];
  double value[250];

  /*  read arrd.jmaxb for axial magnetic flux density distribution */

  if (mag.iaxb)
  {
    /* skip over 7 lines */

    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);

    arrd.jmaxb = 0;
    do
    {
      nvalues = read_line (mlaxb_file, value);
      if (nvalues == 2)  ++arrd.jmaxb;
      else               break;
    }
    while (1);
    rewind (mlaxb_file);

  }

  /*  read arrd.jm for axial magnetic flux density distribution */

  else
  {

    /*  read magnetic scalar or vector potential from mlpot_file  */

    read_line (mlpot_file, value);
    read_line (mlpot_file, value);
    fgets (line, 132, mlpot_file);
    for (i = 0; i <= 9; ++i)
    term[i] = (char)tolower((int)line[i+9]);
    term[10] = '\0';

    mag.ksv = 0;
    if (strcmp(term, "potentials") == 0)  mag.ksv = 1;
    if (strcmp(term, "magnetic f") == 0)  mag.ksv = 2;

    if (mag.ksv == 0)
    error_message("Wrong version of magnetic lens program has been used");

    rewind (mlpot_file);

    /* skip over three lines on mldat_file */

    read_line (mldat_file, value);  /* skip one line */
    nvalues = read_line (mldat_file, value);  /* set mag.nsym */
    mag.nsym = (nvalues >= 2) ? (int)value[2] : 0;
    read_line (mldat_file, value);  /* skip one line */

    /*  read maximum mesh line number jmaxl in z direction  */

    nvalues     = read_line (mldat_file, value);
    arrd.jmaxl0 = (int)value[nvalues];
    arrd.jmaxl  = (mag.nsym == 0) ? arrd.jmaxl0 : 2*arrd.jmaxl0 - 1;

    /*  read maximum mesh line number imaxl in r direction  */

    while (1)
    {
      nvalues = read_line (mldat_file, value);
      if (nvalues == 0) break;
      arrd.imaxl = (int)value[1];
    }

    rewind (mldat_file);

    /*  set some relevant array dimensions  */

    arrd.imml  = 2*arrd.imaxl - 1; /* maximum mesh point number in r direction */
    arrd.jmml  = 2*arrd.jmaxl - 1; /* maximun mesh point number in z direction */
    arrd.ijml  = arrd.imaxl*arrd.jmaxl; /* maximum total mesh line number */
    arrd.ijmml = arrd.imml*arrd.jmml;   /* maximum total mesh point number */
  }

}


/*********************************************************************/
/*********************************************************************/


/* allocate_mag_lens_memory for allocating memory dynamically for ml arrays */

void allocate_mag_lens_memory(void)

{

  if (mag.iaxb)
  {
    /* arrays related to the axial magnetic fields */

    mag.z0  = new_double_vector (0, arrd.jmaxb+1);
    mag.b0  = new_double_vector (0, arrd.jmaxb+1);

    mag.zax = new_double_vector (0, arrd.jmm+1);
    mag.b   = new_double_vector (0, arrd.jmm+1);
  }

  else
  {

    /* arrays related to the mesh of magnetic lens */

    meshl.z   = new_double_vector (0, arrd.ijml+1);
    meshl.r   = new_double_vector (0, arrd.ijml+1);
    meshl.rcz = new_double_vector (0, arrd.ijml+1);
    meshl.rcr = new_double_vector (0, arrd.ijml+1);

    mag.z     = new_double_vector (0, arrd.ijmml+1);
    mag.r     = new_double_vector (0, arrd.ijmml+1);
    mag.v     = new_double_vector (0, arrd.ijmml+1);

    mag.jamag = new_int_vector (0, NPOL+1);
    mag.jbmag = new_int_vector (0, NPOL+1);
    mag.iamag = new_int_vector (0, NPOL+1);
    mag.ibmag = new_int_vector (0, NPOL+1);

    mag.veqp  = new_double_vector (0, NEQP+1);
  }

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_lens_title(void)

{
  double value[50];

  /* set title.titlee as a blank line */

  title.titlem[0] = ' ';
  title.titlem[1] = '\n';

  /* find a line starting with "title" */

  if (mag.iaxb)
  {
    fgets (title.titlem, 132, mlaxb_file);

    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
  }
  else
  {
    fgets (title.titlem, 132, mldat_file);

    read_line (mldat_file, value);
    read_line (mldat_file, value);
  }

}


/**********************************************************************/
/**********************************************************************/


void read_axial_magnetic_fields(void)

{
  int   i, j, ipjp;
  double value[50];
  double zmin, zmax, dz;

  mag.jmaxb = arrd.jmaxb;

  /* set zmin and zmax for the minimum and maximum of gun region */

  zmin = zmax = ele.z[1];
  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  {
    if (zmin > ele.z[i]) zmin = ele.z[i];
    if (zmax < ele.z[i]) zmax = ele.z[i];
  }

  /* set mag.zax as the axial positions of mesh points */

  dz = (zmax-zmin)/(double)ele.jp;
  mag.zax[1] = zmin;
  for (j = 2; j < ele.jp; ++j)  mag.zax[j] = mag.zax[j-1] + dz;
  mag.zax[ele.jp] = zmax;

  /* read mag.b0 form mlaxb_file */

  for (i = 1; i <= mag.jmaxb; ++i)
  {
    read_line (mlaxb_file, value);
    mag.z0[i] = (param.units == 'u')
              ? 1.e-6*(double)value[1]+mag.zml : 1.e-3*(double)value[1]+mag.zml;
    mag.b0[i] = (double)value[2];
  }
  rewind (mlaxb_file);

  /* interpolate and differentiate flux density distribution */
  /* using cubic spline technique                            */

  interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, mag.zax, mag.b, arrd.jmm);

}


/**********************************************************************/
/**********************************************************************/


/* interpolate_flux_densities for interpolating flux density distribution */
/* at some z coordinates for source using a cubic spline curve            */

void interpolate_flux_densities (double z0[], double b0[], int n0,
     double z[], double b[], int n)

{
  int   i, j, k, jp;
  double *s, *t, *u;
  double h, as, bs, cs, ds, d1, d2;

  s = new_double_vector (0, n0+1);
  t = new_double_vector (0, n0+1);
  u = new_double_vector (0, n0+1);

  /* caluclate the cubic spline coefficients s and u */

  calculate_cubic_spline_coefficients (z0, b0, n0, s, t, u);

  /* initialise i and j */
  /* i is used in accessing elements of z and b   */
  /* j is used in accessing elements of z0, b0, s */

  i = 1;
  j = 0;

  /* calculate interpolation coefficients */

  label1:
  ++j;

  jp = j + 1;
  if (jp > n0) goto label4;

  h  = z0[jp] - z0[j];
  as = s[j]/(6.0*h);
  bs = s[jp]/(6.0*h);
  cs = b0[j]/h - s[j]*h/6.0;
  ds = b0[jp]/h - s[jp]*h/6.0;

  /* if z[i] <= z0[1],  set b[i] = b0[1]  */
  /* if z[i] >= z0[n0], set b[i] = b0[n0] */

  label2:
  if (z[i] <= z0[1])
  {
    b[i] = b0[1];
    goto label3;
  }

  if (z[i] >= z0[n0])
  {
    b[i] = b0[n0];
    goto label3;
  }

  /* if z[i] is greater than z0[j+1], increase j by 1 and recalculate */
  /* interpolation coefficients                                       */

  if (z[i] > z0[jp])  goto label1;
  else
  {
    d1 = z0[jp] - z[i];
    d2 = z[i]   - z0[j];
    b[i] = as*d1*d1*d1 + bs*d2*d2*d2 + cs*d1 + ds*d2;
  }

  /* increment i by 1 */

  label3:
  ++i;
  if (i <= n && jp <= n0)  goto label2;

  label4:
  if (jp > n0 && i < n)
    for (k = 1; k <= n; ++k)  b[k] = b0[n0];

  delete_double_vector (s, 0);
  delete_double_vector (t, 0);
  delete_double_vector (u, 0);

}


/**********************************************************************/
/**********************************************************************/


/* calculate_cubic_spline_coefficients for calculating cubic spline */
/* coefficients s                                                   */

void calculate_cubic_spline_coefficients (double x[], double y[], int n,
     double s[], double a[], double d[])

{
  int   i, j;
  double p;

  /* set coefficients d = intervals in x */

  for (i = 1; i < n; ++i) d[i] = x[i+1] - x[i];

  /* set coefficients a and b of symmetric matrix equation */
  /* coefficients b are stored in s                        */

  for (i = 2; i < n; ++i)
  {
    s[i] = 6.0*((y[i+1]-y[i])/d[i] - (y[i]-y[i-1])/d[i-1]);
    a[i] = 2.0*(d[i-1]+d[i]);
  }

  /* solve symmetric matrix equation a * s = b (solution s overwrites b) */

  /* step 1 - gaussian elimination */

  for (i = 3; i < n; ++i)
  {
    p     = d[i-1] / a[i-1];
    s[i] -= p*s[i-1];
    a[i] -= p*d[i-1];
  }

  /* step 2 - backward substitution */

  s[n-1] = s[n-1] / a[n-1];
  for (j = 2; j < n-1; ++j)
  {
    i = n - j;
    s[i] = (s[i]-d[i]*s[i+1])/a[i];
  }

  /* insert zero end curvature conditions s[1] = s[n] = 0 */

  s[1] = 0.0;
  s[n] = 0.0;

}


/**********************************************************************/
/**********************************************************************/


/* read_magnetic_lens_mesh_data for reading the magnetic lens mesh data */
/* from mldat_file                                                      */

/*  ncolumn = number of columns in mesh data table          */
/*  nrow    = number of rows    in mesh data talbe          */
/*  z[]     = z coordinates at each mesh point              */
/*  r[]     = r coordinates at each mesh point              */
/*  il      = number of mesh lines in r direction           */
/*  jl      = number of mesh lines in z direction           */
/*  ip      = number of mesh points in r direction          */
/*  jp      = number of mesh points in z direction          */
/*  m[]     = principal mesh line numbers in z direction    */
/*  n[]     = principal mesh line numbers in r direction    */

void read_magnetic_lens_mesh_data(void)

{
  int   ncolumn, nrow, ncolumn2, nrow2, i, j, k, l, ipjp0, ipjp;
  int   *m, *n, *m2, *n2;
  double zsym2;

  m   = new_int_vector (0, arrd.jmaxl0+1);
  n   = new_int_vector (0, arrd.imaxl+1);
  m2  = new_int_vector (0, arrd.jmaxl0+1);
  n2  = new_int_vector (0, arrd.imaxl+1);

  /* read mesh.z[] = z-coordinates at principal mesh points */

  read_one_table_data (meshl.z,  m,  n,  &ncolumn,  &nrow, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  /* read meshl.r[] = r-coordinates at principal mesh points */

  read_one_table_data (meshl.r, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read meshl.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data (meshl.rcz, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data (meshl.rcr, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* set number of finite elements in z and r directions */

  mag.il  = n[nrow]    - 1;
  mag.jl0 = m[ncolumn] - 1;

  mag.jl  = (mag.nsym == 0) ? mag.jl0 : 2*mag.jl0;

  if (mag.il > arrd.imaxl) error_message ("Too many mesh lines in r direction");
  if (mag.jl > arrd.jmaxl) error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  mag.ip  = 2*mag.il + 1;
  mag.jp0 = 2*mag.jl0 + 1;
  mag.jp  = 2*mag.jl + 1;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
    set_mag_lens_z_and_r_coordinates ( m, n, i, j);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (mag.z, mag.ip, mag.jp0, arrd.imml);
  compact_coordinate_values (mag.r, mag.ip, mag.jp0, arrd.imml);

  /* if mag.nsym = 1, set the positive half of z and r coordinates */

  if (mag.nsym == 1)
  {
    ipjp0 = mag.ip * mag.jp0;

    zsym2 = 2*mag.z[ipjp0];
    for (j = mag.jp0+1; j <= mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      l = (2*mag.jp0-j-1)*mag.ip + i;
      mag.z[k] = zsym2 - mag.z[l];
      mag.r[k] = mag.r[l];
    }
  }

  /* set r coordinates at the axis exactly to zero */

  ipjp  = mag.ip * mag.jp;
  for (i = mag.ip; i <= ipjp; i += mag.ip)  mag.r[i] = 0.0;

  /* add the shift of magnetic lens mag.zml into z coordinates */

  for ( i = 1; i <= ipjp; ++i) mag.z[i] += mag.zml;

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

}


/**********************************************************************/
/**********************************************************************/


/* set_mag_lens_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                      */
/* m[]     = principal mesh line numbers in z direction             */
/* n[]     = principal mesh line numbers in r direction             */


void set_mag_lens_z_and_r_coordinates(int m[], int n[], int i, int j)

{
  int   ia, ib, ja, jb, iaa, iba, iab, ibb;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;

  /* set mesh point numbers (ia, ib, ja, jb) on four edges of the block */

  ia   = 2*n[i-1] - 1;  /* mesh point number i on upper edge */
  ib   = 2*n[i]   - 1;  /* mesh point number i on lower edge */
  ja   = 2*m[j-1] - 1;  /* mesh point number j on  left edge */
  jb   = 2*m[j]   - 1;  /* mesh point number j on right edge */

  /* set z and r coordinates at four vertices of the block */

  iaa  = (j-2)*arrd.imaxl + i-1;  /* index number for upper left vertex */
  iba  = (j-2)*arrd.imaxl + i;    /* index number for lower left vertex */
  iab  = (j-1)*arrd.imaxl + i-1;  /* index number for upper right vertex */
  ibb  = (j-1)*arrd.imaxl + i;    /* index number for lower right vertex */

  zaa = meshl.z[iaa];
  zba = meshl.z[iba];
  zab = meshl.z[iab];
  zbb = meshl.z[ibb];

  raa = meshl.r[iaa];
  rba = meshl.r[iba];
  rab = meshl.r[iab];
  rbb = meshl.r[ibb];

  /* set radii of curvature at four sides of the block */

  rcl = meshl.rcz[iaa];  /* radius of curvature on  left edge */
  rcr = meshl.rcz[iab];  /* radius of curvature on right edge */

  rct = meshl.rcr[iaa];  /* radius of curvature on upper edge */
  rcb = meshl.rcr[iba];  /* radius of curvature on lower edge */

  /*  set z and r coordinates of mesh points in the block  */
  /*  using linear Coons patch                             */

  set_mesh_point_coordinates (mag.z, mag.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, 0.0, 0.0, 0.0, ja, jb, ia, ib, arrd.imml);

}


/**********************************************************************/
/**********************************************************************/


void read_polepiece_data(void)

{
  int   nvalues;
  double value[50];

  /* read each line specifying the polepiece data */

  mag.imag = 0;
  while (1)
  {
    nvalues = read_line (mldat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in polepiece data");
    ++mag.imag;
    mag.jamag[mag.imag] = (int)value[1];
    mag.jbmag[mag.imag] = (int)value[2];
    mag.iamag[mag.imag] = (int)value[3];
    mag.ibmag[mag.imag] = (int)value[4];

    /* if mag.nsym = 1, set polepieces on the positive half plane */

    if (mag.nsym == 1)
    {
      ++mag.imag;
      mag.jamag[mag.imag] = 2*(mag.jl0+1)-(int)value[2];
      mag.jbmag[mag.imag] = 2*(mag.jl0+1)-(int)value[1];
      mag.iamag[mag.imag] = (int)value[3];
      mag.ibmag[mag.imag] = (int)value[4];
    }
  }

  /*  for vector potentials, specify coil windings  */

  if (mag.ksv == 2)
  {
    do
    {
      nvalues = read_line (mldat_file, value);
      if (nvalues > 4)
      {
        ++mag.imag;
        mag.jamag[mag.imag] = (int)value[1];
        mag.jbmag[mag.imag] = (int)value[2];
        mag.iamag[mag.imag] = (int)value[3];
        mag.ibmag[mag.imag] = (int)value[4];

        if (mag.nsym == 1)
        {
          ++mag.imag;
          mag.jamag[mag.imag] = 2*(mag.jl0+1)-(int)value[2];
          mag.jbmag[mag.imag] = 2*(mag.jl0+1)-(int)value[1];
          mag.iamag[mag.imag] = (int)value[3];
          mag.ibmag[mag.imag] = (int)value[4];
        }
      }
      else if (nvalues == 0) break;
      else error_message ("Wrong data specifying coil windings");
    } while (1);

  }

  /*  read excitation from mlpot_file  */

  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  nvalues = read_line (mlpot_file, value);
  if (nvalues > 0)  mag.ani = (double)value[1];
  else
  error_message("Wrong version of magnetic lens program has been used");

  rewind (mlpot_file);

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_potentials(void)

{
  int   i, j, k, l, j5, ja, jb, jc, ipjp, ipjp0;
  double value[50], factor, vc;

  /* skip over four lines on mlpot_file */

  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);

  /* set j5 = first integer equal to or greater than mag.jp  */
  /*          which is an exact multiple of 5                 */

  j5 = ((mag.jp0+4)/5) *5;

  /* loop for reading values of mag.v in groups of 5 */

  for (jc = 5; jc <= j5; jc += 5)
  {

    /* set range of values of j which are to be read */

    ja = jc - 4;
    jb = jc;
    if (jb > mag.jp0) jb = mag.jp0;

    read_line (mlpot_file, value);

    /* read magnetic potential values mag.v for each value of i */

    for (i = 1; i <= mag.ip; ++i)
    {
      read_line (mlpot_file, value);
      k = 1;
      for (j = ja; j <= jb; ++j) mag.v[(j-1)*mag.ip+i] = value[++k];
    }
    read_line (mlpot_file, value);
  }
  read_line (mlpot_file, value);

  /* if mag.nsym = 1, set magnetic scalar potentials at positive half plane */

  ipjp  = mag.ip * mag.jp;

  if (mag.nsym == 1)
  {

    if (mag.ksv == 1)
    {
      ipjp0 = mag.ip*mag.jp0;
      vc    = mag.v[ipjp0];

      for (j = mag.jp0+1; j <= mag.jp; ++j)
      for (i = 1; i <= mag.ip; ++i)
      {
        k = (j-1)*mag.ip + i;
        l = (2*mag.jp0-j-1)*mag.ip + i;
        mag.v[k] = 2.0*vc - mag.v[l];
      }
    }
    else
    {
      for (j = mag.jp0+1; j <= mag.jp; ++j)
      for (i = 1; i <= mag.ip; ++i)
      {
        k = (j-1)*mag.ip + i;
        l = (2*mag.jp0-j-1)*mag.ip + i;
        mag.v[k] = mag.v[l];
      }
    }
  }

  /* find factor for potentials */

  factor = mag.at/mag.ani;

  /* multiply the potentials by the exciation factor */

  for (i = 1; i <= ipjp; ++i)  mag.v[i] *= factor;

}


/**********************************************************************/
/**********************************************************************/


void set_plotting_arrays(void)

{
  int jmax;

  /* allocate some arrays */

  jmax = (ele.jl > ele.il) ? ele.jl : ele.il;
  if (param.m)
  {
    if (jmax < mag.il)  jmax = mag.il;
    if (jmax < mag.jl)  jmax = mag.jl;
  }
  ray.nstep = (int)(4./param.dt)*jmax;

  ray.zrx   = new_double_vector (0, 2*ray.nstep+1);

  plot.x    = new_double_vector (0, ray.nstep+1);
  plot.y    = new_double_vector (0, ray.nstep+1);

}


/**********************************************************************/
/**********************************************************************/


/* plot_equipotentials_and_trajectories for plotting equipotentials */
/* and trajectories in electron source                              */

void plot_equipotentials_and_trajectories(void)

{
  if (param.ieqp)  read_electrostatic_equipotentials();

  if (param.m && mag.iaxb==0 && param.ieqp) read_magnetic_equipotentials();

  plot_config_equip_and_trajectories();

}


/**********************************************************************/
/**********************************************************************/


/* read_electrostatic_equipotentials for reading electrostatic */
/* equipotential values                                        */

void read_electrostatic_equipotentials(void)

{
  int    it, ifound, nindex, k, nc;
  char   line[133], ctest0[133], ctest[133];
  int   line_number = 0, nread;
  double value[3];

  /* find a line starting with "electrostatic equipotentials" */

  ifound = find_line(eqp_file, "electrostatic equipotentials", line,
           &line_number, &it);

  if (ifound)
  {
    ele.ieqp = 0;

    while (fgets (ctest0, 132, eqp_file) != NULL)
    {
      reset_ctest (ctest, ctest0, 132);
      if (strlen(ctest) == 0) continue;
      if (check_keyword1 (ctest, 1, 3))  break;

      ++ ele.ieqp;
      if (ele.ieqp > (int)NEQP)
        error_message("Number of equipotentials exceeds the permissible value");

      nindex  = 0;
      for (k = 1; k < 3; ++k)
      {
        nread = sscanf (ctest+nindex, "%lg%n", &value[k], &nc);
        if (nread < 1) break;
        nindex += nc;
      }
      ele.veqp[ele.ieqp] = value[1];
    }

  }

  rewind (eqp_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_magnetic_equipotentials for reading magnetic */
/* equipotential values                              */

void read_magnetic_equipotentials(void)

{
  int    it, ifound, nindex, k, nc;
  char   line[133], ctest0[133], ctest[133];
  int   line_number = 0, nread;
  double value[3];

  /* find a line starting with "magnetic equipotentials" or "magnetic flux values" */

  if (mag.ksv == 1)
    ifound = find_line(eqp_file, "magnetic equipotentials", line, &line_number, &it);
  else
    ifound = find_line(eqp_file, "magnetic flux values", line, &line_number, &it);

  if (ifound)
  {
    mag.ieqp = 0;
    while (fgets (ctest0, 132, eqp_file) != NULL)
    {
      reset_ctest (ctest, ctest0, 132);
      if (strlen(ctest) == 0) continue;
      if (check_keyword1 (ctest, 1, 3))  return;

      ++ mag.ieqp;
      if (mag.ieqp > (int)NEQP)
        error_message("Number of equipotentials exceeds the permissible value");

      nindex  = 0;
      for (k = 1; k < 3; ++k)
      {
        nread = sscanf (ctest+nindex, "%lg%n", &value[k], &nc);
        if (nread < 1) break;
        nindex += nc;
      }
      mag.veqp[mag.ieqp] = value[1];
    }

  }

  rewind (eqp_file);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_config_equip_and_trajectories for plotting   */
/*  electrodes, dielectrics, equipotentials and rays  */


void plot_config_equip_and_trajectories(void)

{
  int key;
  int kfig;

  kfig = 0;

  do
  {
    if (kfig == 1)
    {
      printf ("Do you want to make another plot? (type y/n)\n");
      key = read_key('n');
      if (key != 'y') break;
    }

    read_plot_data();

    initialise_graphics();

    if (ele.ieqp > 0) plot_electrostatic_equipotentials();
    if (param.m == 1 && mag.iaxb == 0 && mag.ieqp > 0)
      plot_magnetic_equipotentials();

    if (param.iray) plot_trajectories();

    if (param.m == 1)
    {
      if (mag.iaxb == 0) plot_ml_configuration();
      else               plot_axial_flux_density_curve();
    }

    plot_source_configuration();

    write_scale_value();

    write_title ();

    emfin ();

    kfig = 1;

  } while (1);

}


/**********************************************************************/
/**********************************************************************/


/* read_plot_data for reading plot data from terminal */


void read_plot_data(void)

{
  int    key;
  double zc, rc, scale0;

  /*  set recommended values of centre coordinates and scale  */

  set_recommended_value (&zc, &rc, &scale0);

  if (param.units == 'u')
  {
    printf("\nEnter z-coordinate of centre of plot (in microns):\n");
    plot.zcen = 1.e-6 * get_double(1.e6*zc);

    printf("\nEnter r-coordinate of centre of plot (in microns):\n");
    plot.rcen = 1.e-6 * get_double(1.e6*rc);
  }
  else
  {
    printf("\nEnter z-coordinate of centre of plot (in mm):\n");
    plot.zcen = 1.e-3 * get_double(1.e3*zc);

    printf("\nEnter r-coordinate of centre of plot (in mm):\n");
    plot.rcen = 1.e-3 * get_double(1.e3*rc);
  }

  /*  read plot scales in z and r  */

  printf("\nEnter plot scale in z direction:\n");
  plot.scalez = get_double(scale0);

  printf("\nEnter plot scale in r direction:\n");
  plot.scaler = get_double(scale0);

  /*  read plot types (graphics terminal or pen plotter)  */

  printf("\nDo you require screen output ? (y/n)\n");

  do
  {
    key = read_key('y');
    if( key == 'y') plot.igt = 1;
    if( key == 'n') plot.igt = 0;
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


/* set_recommended_value for setting the centre coordinates (zc, rc) */
/* and scale                                                         */


void set_recommended_value(double *zc, double *rc, double *scale0)

{
  int   i, ipjp;
  double zmin, zmax, rmin, rmax, zscale, rscale, scale, width, height;

  /* get the mimimum and maximum values of z and r */

  zmin = ele.z[1];
  zmax = ele.z[1];
  rmin = ele.r[1];
  rmax = ele.r[1];

  ipjp = ele.ip * ele.jp;
  for (i = 1; i <= ipjp; ++i)
  {
    if (zmin > ele.z[i]) zmin = ele.z[i];
    if (zmax < ele.z[i]) zmax = ele.z[i];
    if (rmin > ele.r[i]) rmin = ele.r[i];
    if (rmax < ele.r[i]) rmax = ele.r[i];
  }

  if (param.m == 1)
  {
    ipjp = mag.ip * mag.jp;
    for (i = 1; i <= ipjp; ++i)
    {
      if (zmin > mag.z[i]) zmin = mag.z[i];
      if (zmax < mag.z[i]) zmax = mag.z[i];
      if (rmax < mag.r[i]) rmax = mag.r[i];
    }
  }

  /* set centre coordinate zc and rc */

  if (param.axis)  rmin = -rmax;

  *zc = 0.5 * (zmin+zmax);
  *rc = 0.5 * (rmin+rmax);

  /* set scale value scale0 */

  width  = 0.24;
  height = 0.18;

  zscale = 0.8*width /(zmax-zmin);
  rscale = 0.8*height/(rmax-rmin);

  scale = (zscale < rscale) ? zscale : rscale;

  round_scale( &scale);

  *scale0 = scale;

}


/**********************************************************************/
/**********************************************************************/


void round_scale( double *scale)
{
  double c, factor;
  double test[] = { 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0,
                    6.0, 7.0, 8.0, 9.0, 10.0 };
  int i=0;

  *scale = fabs(*scale);

  c = *scale;

  while (c > 10.0)  c /= 10.0;
  while (c <  1.0)  c *= 10.0;

  while (c > test[i+1]) ++i;

  factor = test[i]/c;

  *scale *= factor;
}


/**********************************************************************/
/**********************************************************************/


/* initialise_graphics for initialising the graphics software */


void initialise_graphics(void)

{
  double wscale, hscale;

  /*  initialize graphics hardware  */

  eminit (plot.igt, plot.ihp, plot.ips, &plot.width, &plot.height);

  /*  set coordinates of plotter window  */

  wscale = plot.width /plot.scalez;
  hscale = plot.height/plot.scaler;
  plot.zmin = plot.zcen - 0.5*wscale;
  plot.zmax = plot.zcen + 0.5*wscale;
  plot.rmin = plot.rcen - 0.5*hscale;
  plot.rmax = plot.rcen + 0.5*hscale;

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


/* plot_box for drawing a box around the plot */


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


/* plot_source_configuration for plotting boundaries, electrodes */
/* of source                                                     */

void plot_source_configuration(void)

{
  int   i, ia, ib, ja, jb;

  /* plot boundaries */

  empen (BLACK);

  ia = 1;
  ib = ele.ip;
  ja = 1;
  jb = ele.jp;

  plot_quadrilateral (ia, ib, ja, jb, 0);

  /*  plot electrodes  */

  empen (THICK_BLACK);

  for (i = 1; i <= ele.iele; ++i)
  {
     ia = 2*ele.iaele[i] - 1;
     ib = 2*ele.ibele[i] - 1;
     ja = 2*ele.jaele[i] - 1;
     jb = 2*ele.jbele[i] - 1;

    plot_quadrilateral (ia, ib, ja, jb, 0);
  }

  /*  plot dielectrics  */

  empen (THICK_BLUE);

  for (i = 1; i <= ele.idie; ++i)
  {
     ia = 2*ele.iadie[i] - 1;
     ib = 2*ele.ibdie[i] - 1;
     ja = 2*ele.jadie[i] - 1;
     jb = 2*ele.jbdie[i] - 1;

    plot_quadrilateral (ia, ib, ja, jb, 0);
  }

}


/**********************************************************************/
/**********************************************************************/


/* plot_quadrilateral for plotting a quadrilateral */
/* of mesh point number ia, ib, ja, jb             */


void plot_quadrilateral(int ia, int ib, int ja, int jb, int n)

{
  int   ma, mb, mc, md, k, m, ip;

  /*  set z and r coordinates  */

  ip = (n == 0) ? ele.ip : mag.ip;
  ma = (ja-1)*ip + ia;
  mb = (ja-1)*ip + ib;
  mc = (jb-1)*ip + ib;
  md = (jb-1)*ip + ia;

  k = 0;
  for (m = ma; m <= mb; ++m)
  {
    ++k;
    if (n == 0)
    {
      plot.x[k] = ele.z[m];
      plot.y[k] = ele.r[m];
    }
    else
    {
      plot.x[k] = mag.z[m];
      plot.y[k] = mag.r[m];
    }
  }

  for (m = mb; m <= mc; m += ip)
  {
    ++k;
    if (n == 0)
    {
      plot.x[k] = ele.z[m];
      plot.y[k] = ele.r[m];
    }
    else
    {
      plot.x[k] = mag.z[m];
      plot.y[k] = mag.r[m];
    }
  }

  for (m = md; m <= mc; ++m)
  {
    ++k;
    if (n == 0)
    {
      plot.x[k] = ele.z[mc+md-m];
      plot.y[k] = ele.r[mc+md-m];
    }
    else
    {
      plot.x[k] = mag.z[mc+md-m];
      plot.y[k] = mag.r[mc+md-m];
    }
  }

  for (m = ma; m <= md; m += ip)
  {
    ++k;
    if (n == 0)
    {
      plot.x[k] = ele.z[ma+md-m];
      plot.y[k] = ele.r[ma+md-m];
    }
    else
    {
      plot.x[k] = mag.z[ma+md-m];
      plot.y[k] = mag.r[ma+md-m];
    }
  }

  /*  plot quadrilateral  */

  plot_line (plot.x, plot.y, 1, k);

  if (param.axis)
  for (m = 1; m <= k; ++m) plot.y[m] = -plot.y[m];
  plot_line (plot.x, plot.y, 1, k);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_line for drawing one line joining a set of points  */


void plot_line(double x[], double y[], int n1, int n2)

{
  int   n;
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


/* plot_ml_configuration for plotting boundaries, polepieces */
/* of magnetic lens                                          */

void plot_ml_configuration(void)

{
  int   i, ia, ib, ja, jb;

  /* plot boundaries */

  empen (MAGENTA);

  ia = 1;
  ib = mag.ip;
  ja = 1;
  jb = mag.jp;

  plot_quadrilateral (ia, ib, ja, jb, 1);

  /*  plot polepieces  */

  empen (THICK_MAGENTA);

  for (i = 1; i <= mag.imag; ++i)
  {
     ia = 2*mag.iamag[i] - 1;
     ib = 2*mag.ibmag[i] - 1;
     ja = 2*mag.jamag[i] - 1;
     jb = 2*mag.jbmag[i] - 1;

    plot_quadrilateral (ia, ib, ja, jb, 1);
  }

}


/**********************************************************************/
/**********************************************************************/

/* plot_electrostatic_equipotentials for plotting electrostatic */
/* equipotentials for the specified values                      */


void plot_electrostatic_equipotentials(void)


{
  int   i, j, k, m, n, lflag, istart, jstart = 0;
  double *d, alpha;
  int    *ldz, *ldr;

  /*  allocate memory for d, ldz and ldr  */

  d   = new_double_vector (0, arrd.ijmm+1);
  ldz = new_int_vector (0, arrd.ijmm+1);
  ldr = new_int_vector (0, arrd.ijmm+1);

  /*  loop for each equipotential value  */

  empen(GREEN);

  for (n = 1; n <= ele.ieqp; ++n)
  {

    /*  set d[] = v[] - veqp[]               */
    /*  if fabs(d[] < 1e-20, set d[] = 1e-20  */

    for (j = 1; j <= ele.jp; ++j)
    for (i = 1; i <= ele.ip; ++i)
    {
      k = (j-1)*ele.ip + i;
      d[k] = ele.v[k] - ele.veqp[n];
      if (fabs(d[k]) < 1.e-20) d[k] = 1.e-20;
    }

    /*  set flag arrays ldz[] and ldr[]  */

    for (j = 1; j <  ele.jp; ++j)
    for (i = 1; i <= ele.ip; ++i)
    {
      k = (j-1)*ele.ip + i;
      if (d[k]*d[k+ele.ip] < 0.0) ldz[k] = 1;
      else ldz[k] = 0;
    }

    for (j = 1; j <= ele.jp; ++j)
    for (i = 1; i <  ele.ip; ++i)
    {
      k = (j-1)*ele.ip + i;
      if (d[k]*d[k+1] < 0.0) ldr[k] = 1;
      else ldr[k] = 0;
    }

    /*  set m = 0 for strat of equipotential  */

    m = 0;

    /*  test for start of equipotential on left-hand z-boundary  */

    lflag = 1;
    istart = 0;
    left:
    do
    {
      ++istart;
      i = istart;
      j = 0;
      if (ldr[j*ele.ip+i]) goto eright;
    } while (istart < ele.ip-1);

    /*  test for start of equipotential on upper r-boundary  */

    lflag  = 2;
    jstart = 0;
    upper:
    do
    {
      ++jstart;
      i = 0;
      j = jstart;
      if (ldz[(j-1)*ele.ip+i+1]) goto elower;
      } while ( jstart < ele.jp-1);

    /*  test for start of equipotential on right_hand z-boundary  */

    lflag = 3;
    istart = 0;
    right:
    do
    {
      ++istart;
      i = istart;
      j = ele.jp;
      if (ldr[(j-1)*ele.ip+i]) goto eleft;
    } while (istart < ele.ip-1);

    /*  test for start of equipotential on lower r-boundary  */

    lflag  = 4;
    jstart = 0;
    lower:
    do
    {
      ++jstart;
      i = ele.ip;
      j = jstart;
      if (ldz[(j-1)*ele.ip+i]) goto eupper;
    } while (jstart < ele.jp-1);

    /*  test for start of equipotential on interior radial mesh line  */

    lflag  = 5;
    jstart = 1;
    interior:
    do
    {
      ++jstart;
      istart = 0;
      do
      {
        ++istart;
        i = istart;
        j = jstart;
        if (ldr[(j-1)*ele.ip+i]) goto eleft;
      } while (istart < ele.ip-1);
    } while (jstart < ele.jp-1);

    /*  test for start of equipotential on interior axial mesh line  */
    /*  is unnecessary, since such line will have been plotted       */

    /*  do next equipotential  */

    goto eloop;

    /*  exit from cuurent quadrilateral at right-hand edge  */

    eright:
    ++j;
    k     = (j-1)*ele.ip + i;
    alpha = d[k]/(d[k]-d[k+1]);
    ++m;
    plot.x[m] = ele.z[k] - alpha*(ele.z[k]-ele.z[k+1]);
    plot.y[m] = ele.r[k] - alpha*(ele.r[k]-ele.r[k+1]);
    ldr[k] = 0;
    if (j == ele.jp) goto plote;
    goto ecurrent;

    /*  exit from current quadrilateral at lower edge  */

    elower:
    ++i;
    k     = (j-1)*ele.ip + i;
    alpha = d[k]/(d[k]-d[k+ele.ip]);
    ++m;
    plot.x[m] = ele.z[k] - alpha*(ele.z[k]-ele.z[k+ele.ip]);
    plot.y[m] = ele.r[k] - alpha*(ele.r[k]-ele.r[k+ele.ip]);
    ldz[k] = 0;
    if (i == ele.ip) goto plote;
    goto ecurrent;

    /*  exit from current quadrilateral at left-hand edge  */

    eleft:
    k     = (j-1)*ele.ip + i;
    alpha = d[k]/(d[k]-d[k+1]);
    ++m;
    plot.x[m] = ele.z[k] - alpha*(ele.z[k]-ele.z[k+1]);
    plot.y[m] = ele.r[k] - alpha*(ele.r[k]-ele.r[k+1]);
    ldr[k] = 0;
    if (j == 1) goto plote;
    --j;
    goto ecurrent;

    /*  exit from current quadrilateral at upper edge  */

    eupper:
    k     = (j-1)*ele.ip + i;
    alpha = d[k]/(d[k]-d[k+ele.ip]);
    ++m;
    plot.x[m] = ele.z[k] - alpha*(ele.z[k]-ele.z[k+ele.ip]);
    plot.y[m] = ele.r[k] - alpha*(ele.r[k]-ele.r[k+ele.ip]);
    ldz[k] = 0;
    if (i == 1) goto plote;
    --i;

    /*  determine side of exit from current quadrilateral  */

    ecurrent:
    k     = (j-1)*ele.ip + i;
    if (ldr[k+ele.ip]) goto eright;
    if (ldz[k+1]) goto elower;
    if (ldr[k])   goto eleft;
    if (ldz[k])   goto eupper;

    /*  end of an interior equipotential forming a closed loop  */

    /*  set final coordinates of loop equal to initial coordinates  */

    ++m;
    plot.x[m] = plot.x[1];
    plot.y[m] = plot.y[1];

    /*  plot equipotential  */

    plote:
    plot_line (plot.x, plot.y, 1, m);

    if (param.axis)
    for (k = 1; k <= m; ++k) plot.y[k] = -plot.y[k];
    plot_line (plot.x, plot.y, 1, m);

    /*  set m = 0 and continue testing for start of an equipotential  */

    m = 0;
    if (lflag == 1) goto left;
    if (lflag == 2) goto upper;
    if (lflag == 3) goto right;
    if (lflag == 4) goto lower;
    if (lflag == 5) goto interior;

    /*  end of loop  */

    eloop:
    ;
  }

  delete_double_vector (d, 0);
  delete_int_vector (ldz, 0);
  delete_int_vector (ldr, 0);

}


/**********************************************************************/
/**********************************************************************/


/* plot_magnetic_equipotentials for plotting magnetic */
/* equipotentials for the specified values            */

void plot_magnetic_equipotentials(void)

{
  int   i, j, k, m, n, lflag, istart, jstart = 0;
  double *d, alpha;
  int    *ldz, *ldr;

  /*  allocate memory for d, ldz and ldr  */

  d   = new_double_vector (0, arrd.ijmml+1);
  ldz = new_int_vector (0, arrd.ijmml+1);
  ldr = new_int_vector (0, arrd.ijmml+1);

  /*  loop for each equipotential value  */

  empen(CYAN);

  for (n = 1; n <= mag.ieqp; ++n)
  {

    /*  set d[] = v[] - veqp[]               */
    /*  if fabs(d[] < 1e-20, set d[] = 1e-20  */

    for (j = 1; j <= mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      d[k] = mag.v[k] - mag.veqp[n];
      if (fabs(d[k]) < 1.e-20) d[k] = 1.e-20;
    }

    /*  set flag arrays ldz[] and ldr[]  */

    for (j = 1; j <  mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      if (d[k]*d[k+mag.ip] < 0.0) ldz[k] = 1;
      else ldz[k] = 0;
    }

    for (j = 1; j <= mag.jp; ++j)
    for (i = 1; i <  mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      if (d[k]*d[k+1] < 0.0) ldr[k] = 1;
      else ldr[k] = 0;
    }

    /*  set m = 0 for strat of equipotential  */

    m = 0;

    /*  test for start of equipotential on left-hand z-boundary  */

    lflag = 1;
    istart = 0;
    left:
    do
    {
      ++istart;
      i = istart;
      j = 0;
      if (ldr[j*mag.ip+i]) goto eright;
    } while (istart < mag.ip-1);

    /*  test for start of equipotential on upper r-boundary  */

    lflag  = 2;
    jstart = 0;
    upper:
    do
    {
      ++jstart;
      i = 0;
      j = jstart;
      if (ldz[(j-1)*mag.ip+i+1]) goto elower;
      } while ( jstart < mag.jp-1);

    /*  test for start of equipotential on right_hand z-boundary  */

    lflag = 3;
    istart = 0;
    right:
    do
    {
      ++istart;
      i = istart;
      j = mag.jp;
      if (ldr[(j-1)*mag.ip+i]) goto eleft;
    } while (istart < mag.ip-1);

    /*  test for start of equipotential on lower r-boundary  */

    lflag  = 4;
    jstart = 0;
    lower:
    do
    {
      ++jstart;
      i = mag.ip;
      j = jstart;
      if (ldz[(j-1)*mag.ip+i]) goto eupper;
    } while (jstart < mag.jp-1);

    /*  test for start of equipotential on interior radial mesh line  */

    lflag  = 5;
    jstart = 1;
    interior:
    do
    {
      ++jstart;
      istart = 0;
      do
      {
        ++istart;
        i = istart;
        j = jstart;
        if (ldr[(j-1)*mag.ip+i]) goto eleft;
      } while (istart < mag.ip-1);
    } while (jstart < mag.jp-1);

    /*  test for start of equipotential on interior axial mesh line  */
    /*  is unnecessary, since such line will have been plotted       */

    /*  do next equipotential  */

    goto eloop;

    /*  exit from cuurent quadrilateral at right-hand edge  */

    eright:
    ++j;
    k     = (j-1)*mag.ip + i;
    alpha = d[k]/(d[k]-d[k+1]);
    ++m;
    plot.x[m] = mag.z[k] - alpha*(mag.z[k]-mag.z[k+1]);
    plot.y[m] = mag.r[k] - alpha*(mag.r[k]-mag.r[k+1]);
    ldr[k] = 0;
    if (j == mag.jp) goto plote;
    goto ecurrent;

    /*  exit from current quadrilateral at lower edge  */

    elower:
    ++i;
    k     = (j-1)*mag.ip + i;
    alpha = d[k]/(d[k]-d[k+mag.ip]);
    ++m;
    plot.x[m] = mag.z[k] - alpha*(mag.z[k]-mag.z[k+mag.ip]);
    plot.y[m] = mag.r[k] - alpha*(mag.r[k]-mag.r[k+mag.ip]);
    ldz[k] = 0;
    if (i == mag.ip) goto plote;
    goto ecurrent;

    /*  exit from current quadrilateral at left-hand edge  */

    eleft:
    k     = (j-1)*mag.ip + i;
    alpha = d[k]/(d[k]-d[k+1]);
    ++m;
    plot.x[m] = mag.z[k] - alpha*(mag.z[k]-mag.z[k+1]);
    plot.y[m] = mag.r[k] - alpha*(mag.r[k]-mag.r[k+1]);
    ldr[k] = 0;
    if (j == 1) goto plote;
    --j;
    goto ecurrent;

    /*  exit from current quadrilateral at upper edge  */

    eupper:
    k     = (j-1)*mag.ip + i;
    alpha = d[k]/(d[k]-d[k+mag.ip]);
    ++m;
    plot.x[m] = mag.z[k] - alpha*(mag.z[k]-mag.z[k+mag.ip]);
    plot.y[m] = mag.r[k] - alpha*(mag.r[k]-mag.r[k+mag.ip]);
    ldz[k] = 0;
    if (i == 1) goto plote;
    --i;

    /*  determine side of exit from current quadrilateral  */

    ecurrent:
    k     = (j-1)*mag.ip + i;
    if (ldr[k+mag.ip]) goto eright;
    if (ldz[k+1]) goto elower;
    if (ldr[k])   goto eleft;
    if (ldz[k])   goto eupper;

    /*  end of an interior equipotential forming a closed loop  */

    /*  set final coordinates of loop equal to initial coordinates  */

    ++m;
    plot.x[m] = plot.x[1];
    plot.y[m] = plot.y[1];

    /*  plot equipotential  */

    plote:
    plot_line (plot.x, plot.y, 1, m);
    for (k = 1; k <= m; ++k) plot.y[k] = -plot.y[k];
    plot_line (plot.x, plot.y, 1, m);

    /*  set m = 0 and continue testing for start of an equipotential  */

    m = 0;
    if (lflag == 1) goto left;
    if (lflag == 2) goto upper;
    if (lflag == 3) goto right;
    if (lflag == 4) goto lower;
    if (lflag == 5) goto interior;

    /*  end of loop  */

    eloop:
    ;
  }

  delete_double_vector (d, 0);
  delete_int_vector (ldz, 0);
  delete_int_vector (ldr, 0);

}


/**********************************************************************/
/**********************************************************************/


void plot_axial_flux_density_curve(void)

{
  double *x, *y, ymin, ymax, dy, bmin, bmax, db;
  int   i;
  char   c[21];

  x = new_double_vector (0, ele.jp+1);
  y = new_double_vector (0, ele.jp+1);

  /* set ymin, ymax, dy */

  dy = 0.8*(plot.rmax - plot.rmin);

  ymin = plot.rcen - 0.5*dy;
  ymax = plot.rcen + 0.5*dy;

  /* find minimum and maximum value of flux densities */

  bmin = 1.e6;
  bmax = -1.e6;
  for (i = 1; i <= ele.jp; ++i)
  {
    if (bmin > mag.b[i]) bmin = mag.b[i];
    if (bmax < mag.b[i]) bmax = mag.b[i];
  }
  db = bmax - bmin;

  /* set y[] = normalised B */

  for (i = 1; i <= ele.jp; ++i)
  {
    x[i] = mag.zax[i];
    y[i] = (db == 0.0) ? ymin : ymin + (mag.b[i]-bmin)*dy/db;
  }

  /* plot axial flux density distribution */

  empen(THICK_BLUE);
  plot_line (x, y, 1, ele.jp);

  /* plot upper and lower boundary */

  x[1] = mag.zax[1];
  x[2] = mag.zax[ele.jp];
  y[1] = ymin;
  y[2] = ymin;
  empen(THICK_BLACK);
  plot_line (x, y, 1, 2);
  y[1] = ymax;
  y[2] = ymax;
  plot_line (x, y, 1, 2);

  /* write bmin and bmax on the plot */

  empen(BLACK);
  sprintf(c, "Bmin %8.5f Teslas", bmin);
  emtext(1, 4, c);
  sprintf(c, "Bmax %8.5f Teslas", bmax);
  emtext(1, 36, c);

  delete_double_vector (x, 0);
  delete_double_vector (y, 0);

}


/**********************************************************************/
/**********************************************************************/


/* plot_trajectories for reading the coordinates for each trajectory */
/* and plot out them                                                 */

void plot_trajectories(void)

{
  int   recl, iend;
  double head[3];

  /*  loop for each ray  */

  empen (RED);

  recl = 0;
  do
  {

    /*  read coordinates from ray_file and store them in x[] and y[]  */

    direct_access_read (ray_file, recl, head, 1, 2);
    recl += 2*sizeof(double);
    if (head[1] < -9.e7 && head[2] < -9.e7)  break;
    iend = (int)head[1] - 2;

    read_and_plot_ray (&recl, 1, iend);
  }
  while (1);

}


/**********************************************************************/
/**********************************************************************/



void read_and_plot_ray( int *recl, int is, int ie)

{
  int its, ite, it, it2, j;

  its = is;

  do
  {
    ite = its + 2*ray.nstep - 1;
    if (ite > ie)  ite = ie;

    it = ite - its + 1;

    direct_access_read (ray_file, *recl, ray.zrx, 1, it);

    *recl += it*sizeof(double);

    it2 = it/2;

    for (j = 1; j <= it2; ++j)
    {
      plot.x[j] = ray.zrx[j+j-1];
      plot.y[j] = ray.zrx[j+j];
    }
    plot_line (plot.x, plot.y, 1, it2);

    if (param.axis)
    for (j = 1; j <= it2; ++j)  plot.y[j] = - plot.y[j];
    plot_line (plot.x, plot.y, 1, it2);

    if (ite < ie)  its += it;
    else  break;

  }
  while (1);

}


/*********************************************************************/
/*********************************************************************/


/*  direct_access_read for reading unformatted data from a file  */
/*                     in random access mode                     */

/*  fp     = file pointer            */
/*  offset = offset in bytes         */
/*  a[]    = double precision array  */
/*  is     = starting index of a[]   */
/*  ie     = ending index   of a[]   */


void direct_access_read(FILE *fp, int offset, double a[], int is, int ie)

{
  int ier;

  ier = fseek ( fp, offset, SEEK_SET );
  if (ier==-1)
  {
    printf("offset  %5ld \n", offset);
    error_message("in fseek in direct access read");
  }

  ier = fread ( (void*)&a[is], sizeof(double), (int)(ie-is+1), fp);
  if (ier==-1) error_message("in read in direct access read");

}


/**********************************************************************/
/**********************************************************************/


/* write_scale_value for writing scale value on plot */


void write_scale_value(void)

{
  char c[20];
  double wscale, hscale, x1, x2, y1, y2, svalue0, svalue, swidth;
  int   icol, irow;

  /*  set the coordinates for scale bar  */

  swidth  = 0.2;
  svalue0 = 1000.*swidth*plot.width/plot.scalez;
  svalue  = real_close_to_a_factor_of_integer (svalue0);
  swidth  = svalue*plot.scalez / (1000.*plot.width);

  wscale = plot.width  / plot.scalez;
  hscale = plot.height / plot.scaler;

  x1 = plot.zcen + 0.5*swidth*wscale;
  x2 = plot.zcen - 0.5*swidth*wscale;
  y1 = plot.rmin + 0.01*hscale;
  y2 = plot.rmin + 0.03*hscale;

  /*  plot scale bar  */

  empen (BLACK);
  emmove (x1, y2);
  emdraw (x1, y1);
  emdraw (x2, y1);
  emdraw (x2, y2);

  /*  set scale value in a string c  */

  if (param.units == 'u')
  {
    svalue = 1.e6*swidth*plot.width/plot.scalez;
    sprintf(c, "%8.3f um", svalue);
  }
  else
  {
    svalue = 1000.*swidth*plot.width/plot.scalez;
    sprintf(c, "%8.3f mm", svalue);
  }

  /*  plot scale value  */

  icol = 41 - strlen(c)/2;
  irow = 2;

  emtext ( icol, irow, c);

  /*  set the coordinates for scale bar in r  */

  swidth  = 0.265;
  svalue0 = 1000.*swidth*plot.height/plot.scaler;
  svalue  = real_close_to_a_factor_of_integer (svalue0);
  swidth  = svalue*plot.scaler/(1000.*plot.height);

  x1 = plot.zmax - 0.03*wscale;
  x2 = plot.zmax - 0.01*wscale;
  y1 = plot.rmin + 0.05*hscale;
  y2 = y1 + swidth*hscale;

  /*  plot scale bar  */

  empen (BLACK);
  emmove (x1, y1);
  emdraw (x2, y1);
  emdraw (x2, y2);
  emdraw (x1, y2);

  /*  set scale value in a string c  */

  if (param.units == 'u')
  {
    svalue = 1.e6*swidth*plot.height/plot.scaler;
    sprintf(c, "%8.3f um", svalue);
  }
  else
  {
    svalue = 1000.*swidth*plot.height/plot.scaler;
    sprintf(c, "%8.3f mm", svalue);
  }

  /*  plot scale value  */

  icol = 80 - strlen(c);
  irow = 1;

  emtext ( icol, irow, c);

}


/**********************************************************************/
/**********************************************************************/


/* real_close_to_a_factor_of_integer for setting a real value */
/* which is close to a factor of an integer                   */


double real_close_to_a_factor_of_integer(double x)

{
  double value, x0, s, xl;
  int   lx;

  /*  check if x is in the range between 1 and 10  */

  x0 = x;
  s  = 1.0;
  do
  {
    if (x0 >= 1.0 && x0 <= 10.0) break;
    if (x0 < 1.0)
    {
      x0 = 10.0 * x0;
      s  = 0.1  * s;
    }

    if (x0 > 10.0)
    {
      x0 = 0.1  * x0;
      s  = 10.0 * s;
    }

  } while (1);

  lx = (int)x0;
  xl = (double)lx;

  if (x0 <= xl+0.25)
    value = xl * s;
  else if (x0 < xl+0.75)
    value = (xl+0.5) * s;
  else
    value = (xl+1.0) * s;

  return value;

}


/**********************************************************************/
/**********************************************************************/


/* write_title for writing title on plot */

void write_title(void)

{
  int icol, irow;

  /*  select pen 7  */

  empen(BLACK);

  /*  calculate starting position for writing out source title  */

  icol = 41 - strlen(title.titlee)/2;
  irow = 39;

  /*  write title on plot  */

  emtext (icol, irow, title.titlee);

  if (param.m == 1)
  {

    /*  calculate starting position for writing out title  */

    icol = 41 - strlen(title.titlem)/2;
    irow = 38;

    /*  write title on plot  */

    emtext (icol, irow, title.titlem);
  }

}


/**********************************************************************/
/**********************************************************************/


int read_key(int old_value)

{
  /* returns ASCII value of the first letter entered from keyboard */

  char line[102];
  char response;
  int key, max = 100;
  int not_empty;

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
  int valid, i = 0, max = 100;
  char line[102];
  int not_empty;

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
