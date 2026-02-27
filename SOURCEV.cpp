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


//                              Program SOURCEV

//       For computing the potential distributions in electron or ion
//          sources using the second-order finite element method,
//          with space charge effects, thermal velocity effects
//           and magnetic focusing fields taken into account

//   (Magnetic focusing fields are computed with second-order FEM Programs)


// ======================================================================


// **********************************************************************
// **********************************************************************

    
                            // include files

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <ctype.h>


// **********************************************************************
// **********************************************************************


                      // global array dimensions


//   NPTS   =   9 = number of points in one second order finite element
//   NPDS   =  16 = number of partial derivatives for one element
//   NFES   =  45 = number of finite element coefficients for one element
//   NCAT   =  20 = maximum permitted number of cathode regions
//   NG     =   4 = number of gaussian integration points on one line
//   NL     =   3 = number of points on one side of element
//   MNG    =  16 = number of gaussian integration points in an element
//   MNLG   = 144 = number of integration points in an element
//   NP     = 720 = number of factorised coefficients in an element

const int NPTS  = 9;  
const int NPDS  = 16;
const int NFES  = 45;
const int NCAT  = 20;

const int NG    = 4;
const int NL    = 3;
const int MNG   = 16;   // NG * NG
const int MNLG  = 144;  // NL * NL * NG * NG
const int NP    = 720;  // NFES * NG * NG


// **********************************************************************
// **********************************************************************


                          // global structures

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -


struct array_dimensions
{
  int imax, jmax, imm, jmm, ijm, ijmm;
  int imaxl, jmaxl, jmaxl0, imml, jmml, ijml, ijmml, jmaxb;
  int lmax, kk;
}
arrd;


// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct title_data
{
  char titlee[133], titlem[133], roote[31], rootm[31], keywords[50][26];
}
title;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct cathode_data
{
  double tc[NCAT+1], w[NCAT+1], a[NCAT+1], cjab[NCAT+1];
  double cur, curold, *arc, *rc, *vqc, zedge, redge, zedge_min, redge_min;
  double *rcc, *ec, *ec0, *dec, *vc, *vc0, *dvc,
         *hc, *cj, *cj0, *ci, *si, *sis;
  double factor, c, err_cur, err_cur0;
  int    it[NCAT+1][3], num, kt, ic0, icd;
  int    *kst, *iqc;
  char   *type;
}
cathode;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct parameters_data
{
  double eta, eps0, sktm, dv, mion, eion, vion, aion, dt, pedge;
  double epsv, epsc, epst;
  int    ltm, iter, iterm, joutput;
  int    m, sym, el, st, axis;
  char   root[31], lp, sc, icat, electron, gion, lmis, units;
}
param;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct constants_data
{
  double e, m, pi, mu0, e0, k, h;
}
constant;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct liquid_metal_ion_emission
{
  double rtip, lprot, shape, denl, surt, fc, cur, vi, t, w, h, coef, coefx;
  int    icoef, icur;
}
lmis;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mesh_data
{
  double *z, *r, *rcz, *rcr;
}
mesh;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct electrostatic_gun_data
{
  double *z, *r, *v, *v0, *vsp, *vrel, *epsr;
  double sl, uq, vq, uq0;
  double *amap, *bmap, *duv;
  double ez, er, ezz, err, ezr, vi, vcat;
  double *zcr, *rcr, *scr, *zcr0, *rcr0, *scr0;

  double *f, *p, *c0, *c;
  double *rho, *q;
  double *area, *vol;
  double *vl, *vo, *vr;

  int    il, jl, ip, jp, jelax;
  int    iq, jq, jq0, jqmax, jqmax0;
  int    *icr, *icr0;
  int    iqt, jqt, *iqi, *jqi;
  int    *iflag, iele;
  char   *eflag, *fflag;

  double rshift;
}
ele;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct magnetic_lens_data
{
  double *z, *r, *v;
  double *z0, *b0, *zax, *b, *b1, *b2, *b3;
  double sl, uq, vq;
  double *amap, *bmap, *duv;
  double ez, er, ezz, err, ezr, vi;
  double zml, at, ani;
  int    il, jl, ip, jp, jl0, jp0, jmaxb;
  int    iq, jq;
  int    iqt, jqt, *iqi, *jqi;
  int    nsym, ksv, iaxb;
  int    *iflag, imag;
  char   *fflag;
}
mag;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mag_lens_mesh_data
{
  double *z, *r, *rcz, *rcr;
}
meshl;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mapping_data
{
  double a0, a1, a2, a3, a4, a5, a6, a7, a8;
  double b0, b1, b2, b3, b4, b5, b6, b7, b8;
}
map;
 
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct gaussian_integration_data
{
  double *xg, *pp, *qq, *ss, *tt, *ww;
}
gauss;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct ray_data
{
  double *zint, *rint, *sint, *zct, *rct, zexread, zexit, zenread, zleft, zent;
  double *ci, *cj, *sem, dsem;
  double *sigma, *ren, *renold, sig[5], *out[5], zrint[3];
  double zq, rq, xq, yq, thq, zq0, rq0, zdotq, xdotq, ydotq, rp;
  double z2, x2, y2, z3, x3, y3, t0;
  double err_ren;
  double alpha, phi, xt0, yt0, zt0, xdt0, ydt0, zdt0,
         *xqi, *yqi, *zqi, *xdi, *ydi, *zdi;
  int    lti, ic0, icd, lexit, itstep, recl, nstep;
  int    icutoff, ihit, iexit, iright, ileft, iouter, *kst, *kexit;
  char   *temi;
}
ray;


// **********************************************************************
// **********************************************************************


                       // global file pointers

FILE*  dat_file;
FILE*  par_file;
FILE*  pot_file;
FILE*  fcs_file;
FILE*  ray_file;
FILE*  gfcs_file;
FILE*  mldat_file;
FILE*  mlaxb_file;
FILE*  mlpot_file;


// **********************************************************************
// **********************************************************************


                      // function prototypes


// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void read_data( int argc, char *argv[]);

  void   write_heading();

  void   open_source_files( int argc, char *argv[]);

  FILE*  open_one_file( char *root, char *extension, char *mode);

  void   set_physical_constants();

  void   set_default_parameters();

  void   set_keywords();

  void   check_spelling_of_keywords();

  void   reset_ctest( char ctest[], char ctest0[], int k);

  int    check_keywords( char ctest[], int it1, int it2);

  void   read_parameters_from_keywords();

    void   read_source_title();

    void   read_units();

    void   read_rotational_symmetry();

    void   read_planar_symmetry();

    void   read_with_axis();

    void   read_without_axis();

    void   check_symmetry_conditions();

    void   read_electrostatic_lens();

    void   read_cathode_parameters();

    void   read_gas_ion_emission();

    void   read_liquid_metal_ion_emission();

    void   read_magnetic_lens();

    void   read_space_charge();

    void   read_relativity();

    void   read_energy_spread();

    void   read_emission_edge_definition();

    void   read_iccg_accuracy();

    void   read_save_trajectories();

    void   read_exit_plane();

    void   read_entrance_plane();

    void   read_cathode_j_output();

  void   set_source_array_dimensions();

    int    find_line( FILE *fp, char key_word[31], char line[],
           int *line_number, int *it);

    int    read_line( FILE *unit, double value[]);

    void   error_message( char s[]);

  void   allocate_source_memory();

    int    *new_int_vector( int nl, int nh);

    double *new_double_vector( int nl, int nh);

    char   *new_char_vector( int nl, int nh);

    void   delete_int_vector( int *p, int nl);

    void   delete_double_vector( double *p, int nl);

    void   delete_char_vector( char *p, int nl);

  void   read_electrostatic_source_data();

    void   read_source_mesh_data();

      void   read_one_table_data( double aux[], int m[], int n[],
             int *ncolumn, int *nrow, FILE *unit, int imax, int jmax);
 
      void   check_principal_mesh_numbers( int m[], int n[], int m2[], int n2[],
             int ncolumn, int nrow, int ncolumn2, int nrow2);

      void   set_source_z_and_r_coordinates( int m[], int n[],
             int i, int j, int nrow);

      double set_curvature_centre( int i, double rc);

      void   set_mesh_point_coordinates( double z[], double r[],
             double za, double ra, double zb, double rb, double zc, double rc,
             double zd, double rd, double rcl, double rcr, double rct,
             double rcb, double rc1, double rc2, double ax,
             int ja, int jb, int ia, int ib, int imm);

      void   straight_line_or_circle_arc( double *px, double *py,
             double x1, double y1, double x2, double y2, double rc,
             double t, double slt);

      double arctan2( double y, double x);

      void   compact_coordinate_values( double z[], int ip, int jp, int imm);

      void   shift_r_coordinates();

    void   read_electrode_data();

      void   set_flags_inside_or_adjacent_to_material
             ( int ja, int jb, int ia, int ib, int il, int jl,
               int iflag[], int id);

    void   read_boundary_potentials();

      void   set_arc_lengths_along_boundary( double s1[], double z1[],
             double r1[], int ip);

      void   read_potentials_along_boundary( double vl[], double s1[],
             int iboun);

  void   read_magnetic_lens_data();

    void   open_mag_lens_files();

    void   set_mag_lens_array_dimensions();

    void   allocate_mag_lens_memory();

    void   read_magnetic_lens_title();

    void   read_axial_magnetic_fields();

      void   calculate_derivatives( double z[], double b[], int n, double b1[]);

      void   calculate_cubic_spline_coefficients( double x[], double y[],
             int n, double s[], double a[], double d[]);

      void   interpolate_flux_densities( double z0[], double b0[],
             int n0, double z[], double b[], int n);

    void   read_magnetic_lens_mesh_data();

      void   set_mag_lens_z_and_r_coordinates( int m[], int n[],
             int i, int j);

      void   read_polepiece_data();

      void   read_magnetic_potentials();

  void   initialize_some_variables();

  void   set_source_and_ml_mapping_coefficients();

    void   set_mapping_coefficients_array( double z[], double r[],
           double amap[], double bmap[], int il, int jl);

  void   read_initial_ray_conditions();

  void   compute_initial_ray_coordinates();

    void   set_ray_position_in_el( double *z0, double *x0, double *y0,
           int *iq, int *jq);
 
   void   compute_initial_parameters( double z[], double r[],
          double am[], double bm[], double *z0, double *x0,
          double *y0, int *iq, int *jq, int ip, int jp);

     int    set_intersection_point( double *zi, double *xi, double *yi,
            double tal, double cph, double sph, double z1, double r1,
            double z2, double r2);

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void set_fe_coefficients();

  void   set_area_of_each_element();

  double calculate_line_length( double x1, double y1, double x2, double y2);

  void   set_fe_f_coefficients();

  void   set_multipliers_for_lagrange_functions();

  void   set_mapping_coefficients_for_one_element
         ( double amap[], double bmap[], int i, int j, int il);

  void   set_fe_c_coefficients();

  void   set_fe_p_coefficients();

  void   reset_p_and_c_inside_electrodes();

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void compute_potentials_and_space_charge();

  void   compute_potential_distribution();

    void   compute_incomplete_choleski_decomposition();

      void   decompose_first_column( double xd, int *nd, int *lob);

      void   decompose_two_columns( int *k, int ka, int kb, double xd,
             int *nd, int loa, int *lob);

  void   insert_space_charge_terms();

  void   set_potential_approximation();

  void   solve_fe_equations_by_iccg_method();

    void   multiply_fe_matrix( double a[], double c[], int ip1, int it);

    void   multiply_fe_matrix_for_first_column
           ( double a[], double c[], int ip1);

    void   multiply_fe_matrix_for_other_columns( double a[], double c[],
           int ip1, int *ix, int *k, int ka, int kb, int lo);

    void   solve_fe_equation_from_decomposed_coefficients
           ( double c[], double a[], int ip1, int it);

    void   iccg_forward_substitution_for_first_column
           ( double c[], double a[], int ip1);

    void   iccg_forward_substitution_for_other_columns( double c[], double a[],
           int ip1, int *ix, int *k, int ka, int kb);

    void   iccg_divide_by_diagonal_matrix( double c[], int ip1, int it);

    void   iccg_backward_substitution_for_last_column
           ( double c[], int ip1, int *ix, int *k);

    void   iccg_backward_substitution_for_other_columns
           ( double c[], int ip1, int *ix, int *k, int lo);

  void   add_boundary_potentials_into_potential_array();

  void   compute_cathode_current_densities();

    void   set_cumulative_lengths_on_cathode();

    void   set_cathode_fields( double v[], double ec[], double vc[]);

      void   set_intersection_between_mesh_and_normal_line
             ( double *hx, double *vx, double x1, double y1,
               double x2, double y2, double v[], int imesh);

    void   compute_current_densities_on_cathode( double ec[], double vc[]);

      double calculate_cathode_current_density( double ec, double vc,
             int i, int l);
 
    void   set_emission_edge( double pedge);

    void   adjust_vsp_for_new_current_densities();

      void   set_increment_of_cathode_fields();

    void   determine_factor_for_new_current();

      void   set_new_cathode_fields( double factor);

      void   set_new_potentials();
 
      void   reset_current_densities_on_cathode();

      void   reset_potentials_adjacent_to_cathode();

    void   compute_current_density_for_ray_tubes();

    void   set_intersection_coordinates_between_two_lines
           ( double *xc, double *yc, double x1, double y1, double x2,
             double y2, double x3, double y3, double x4, double y4);

  void   compute_trajectories_and_space_charge( int kk);

    void   set_initial_conditions_for_trajectories( int kk);

    void   initialize_raytrace_values();

    void   compute_thermal_trajectory();

      void   set_initial_thermal_ray( double *va2);

      void   set_initial_thermal_ray_for_lens( double *va);

    void   compute_one_trajectory_by_ps_method
           ( double veli, double ren[], double *xout, double *yout, 
             double *xslope, double *yslope, int itraj, int kk);

    void   compute_electrostatic_and_magnetic_fields( double veli, double ren[]);

      void   compute_electrostatic_field_components
             ( double veli, double ren[], int *ihite);

      int    check_point_inside_mesh( double z[], double r[],
             int ip, int jp, int *fl);

      int    compute_field_components( double v[], double duv[],
             double amap[], double bmap[], int iflag[], char fflag[],
             double *sl, double *uq, double *vq, int iq, int jq,
             int il, double coef);

        void   transfer_z_and_r_to_u_and_v( double *uq, double *vq);

        void   set_potential_derivatives_to_u_v
               ( double duv[], double v[], double amap[], double bmap[],
                 int iflag[], char fflag[], int iq, int jq, int il);

        void   compute_cross_term_derivatives( double uvc[], double v[],
               int k, int il);

        void   compute_derivatives_at_vertices( double uvv[], double uvc[],
               double v[], double amap[], double bmap[], int k, int iq, int jq,
               int il, int lo0, int lo1, int lo2, int lo3, int lo4);

        void   set_derivatives_of_z_r_to_u_v
               ( double a[], double u, double v);

        void   set_elements_of_inverse_array( double ai[], double a[]);

        void   multiply_matrices_a_and_ai( double a[], double ai[], double p[]);

        void   solve_full_matrix_equation( double a[], double b[], int ll);

      void   compute_derivatives_at_middle_nodes
             ( double uvm[], double uvv[], double uvc[], double v[],
               double amap[], double bmap[], int k, int iq, int jq,
               int il, int lo0, int lo1, int lo2, int lo3, int lo4);

      void   compute_potential_and_field( double *vi, double *ez,
             double *er, double *ezz, double *err, double *ezr,
             double v[], double amap[], double bmap[], double duv[],
             double uq, double vq, double coef, int iq, int jq, int il);

        void   set_shape_function_and_derivatives
               ( double an[], double an1[], double an2[], double x);

        double compute_potential_derivatives
               ( double au[], double av[], double vx[]);

      void   set_crossing_point( double ren[]);

      void   compute_magnetic_field_components( int *ihitm);

    void   compute_next_step_of_trajectory_by_ps_method( double zexit, int itraj);

      void   set_acceleration_components();

  void   compute_trajectory_and_space_charge( int itraj, int ipt, int kk);

    void   set_initial_velocity_of_trajectory( int itraj, double *vi);

    void   direct_access_write( FILE *fp, int recno, int recl, double a[],
           int is, int ie);

    void   compute_current_over_velocity_for_ray_tube( int itraj);

    void   compute_i_over_v_in_one_mesh_column
           ( double cit, double zc, double rc, double zu, double ru, double su,
             int iu, double zl, double rl, double sl, int il,
             double alpha, double re, double sigma, int j, int itraj);

      double compute_cross_section_area_of_ray_tube
             ( double zu, double ru, double zl, double rl);

      void   set_i_over_v_in_relevant_elements
             ( double tarea, double cit, double zu, double ru, double su,
               int iu, double zl, double rl, double sl, int il, int j);

      void   set_i_over_v_in_one_element( double tarea, double cit,
             double zu, double ru, double su, double zl, double rl, double sl,
             int k, int ij);

      void   calculate_ratio_of_r_and_sigma( double rsig[], double res);

      void   calculate_intersection_point( double *x0, double *y0,
             int *i0, double zc, double rc, double alpha, double r,
             int j, double asign);

      void   assign_appropriate_currents( double cix[],
             double zx[], double rx[], double cit);

      void   set_space_charge_densities();

  void   set_space_charge_densities_adjacent_to_cathode();

  void   set_space_charge_terms_used_in_fe_equations();

  int    converged();

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void write_out_results();

    void   write_out_source_parameters();

    void   write_out_trajectories_at_exit_plane();

    void   write_out_potentials();



// **********************************************************************
// **********************************************************************


                         // main function


int main( int argc, char *argv[])

{
  read_data( argc, argv);

  set_fe_coefficients();

  compute_potentials_and_space_charge();

  write_out_results();

  return ( 0);
}


// **********************************************************************
// **********************************************************************


                     // Step 1 - Read the Data


void read_data( int argc, char *argv[])

{
  write_heading();

  open_source_files( argc, argv);

  printf( "\nStep 1 - Reading Data\n\n");

  set_physical_constants();

  set_default_parameters();

  set_keywords();

  check_spelling_of_keywords();

  read_parameters_from_keywords();

  set_source_array_dimensions();

  allocate_source_memory();

  read_electrostatic_source_data();

  read_magnetic_lens_data();

  initialize_some_variables();

  set_source_and_ml_mapping_coefficients();

  read_initial_ray_conditions();
}


// **********************************************************************
// **********************************************************************


void write_heading( void)

{
  printf( "\n\n");

  printf( "     ******************************************************************\n");
  printf( "     *                                                                *\n");
  printf( "     *                          SOURCE V2.0                           *\n");
  printf( "     *                                                                *\n");
  printf( "     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf( "     *                                                                *\n");
  printf( "     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *\n");
  printf( "     *                                                                *\n");
  printf( "     ******************************************************************\n");

  printf( "\n\n");

  printf( "         Program SOURCEV   For Computing Potential Distributions\n");
  printf( "         ---------------   -------------------------------------\n");
  printf( "                           of Electron or Ion Sources\n");
  printf( "                           --------------------------\n");

  printf( "\n\n");
}


// **********************************************************************
// **********************************************************************


void open_source_files( int argc, char *argv[])

{
  if ( argc > 1)
    strcpy( param.root, argv[1]);
  else
  {
    printf( "\nEnter Electron Source (or Lens) Root Filename:   ");
    gets( param.root);
  }

  printf( "\nOpening files:\n\n");

  dat_file = open_one_file( param.root, "dat", "r");
  par_file = open_one_file( param.root, "par", "w");
  pot_file = open_one_file( param.root, "pot", "w");

  /* set the default name of title as root filename */

  strcpy( title.titlee, param.root);
}


// **********************************************************************
// **********************************************************************


FILE* open_one_file( char *root, char *extension, char *mode)

{
  char filename[35], *io;
  FILE *fp;

  strcpy( filename, root);
  strcat( filename, ".");
  strcat( filename, extension);

  io = ( *mode == 'r') ?  " input" : "output";

  fp = fopen( filename, mode);

  if ( fp)
  {
    printf( "     %s    (%6s) \n", filename, io);
    return fp;
  }
  else
  {
    printf( "\n***** Error - can\'t open %s file:  %s \n", io, filename);
    exit( 1);
    return( 0);
  }
}


// **********************************************************************
// **********************************************************************


void set_physical_constants()

{
  constant.e   = 1.6021892e-19;          // electron charge
  constant.m   = 9.109534e-31;           // electron mass
  constant.pi  = 4.0*atan(1.0);          // 3.1415926
  constant.mu0 = 4.e-7*constant.pi;      // permeability in free space
  constant.e0  = 8.85418782e-12;         // permittivity in vacuum
  constant.k   = 1.380662e-23;           // Boltzmann constant
  constant.h   = 6.626176e-34;           // Planck constant
}


// **********************************************************************
// **********************************************************************
  

void set_default_parameters()

{
  double c;

  c                = 2.99792458e8; // speed of light (m/sec)

  param.eta        = constant.e/constant.m;
                                   // charge / mass of electron
  param.eps0       = param.eta/(2.0*c*c);
                                   // relativistic correction constant

  param.eion       = 1.0;          // charge of liquid metal ion = 1
  param.mion       = 56.0;         // mass of liquid metal ion = 56

  cathode.num      = 1;            // number of sections of cathode  = 1
  cathode.it[1][1] = 1;            // mesh element number
                                   // specifying emission area from 1
  cathode.it[1][2] =1000;          // mesh element number
                                   // specifying emission area to 1000
  cathode.tc[0]    = 300.0;        // cathode temperature (deg K)
  cathode.tc[1]    = 300.0;        // cathode temperature (deg K)
  cathode.w[0]     = 4.5;          // work function (eV)
  cathode.w[1]     = 4.5;          // work function (eV)
  cathode.a[0]     = 60.e4;        // Richardson constant (A/m**2/K)
  cathode.a[1]     = 60.e4;        // Richardson constant (A/m**2/K)
  cathode.kt       = 40;           // number of intervals
                                   // in one semi-element on cathode

  param.sym        = 1;            // flag specifying rotational symmetry = 1

  param.axis       = 1;            // flag specifying existence of symmetry axis = 1

  param.el         = 0;            // flag specifying a source or a lens
                                   // (0 = source and 1 = lens)
  param.st         = 1;            // flag for saving trajectories (1 = on)

  param.m          = 0;            // flag specifying magnetic lens (0 = none)
  mag.zml          = 0.0;          // displacement of mag lens
  mag.at           = 0.0;          // excitation of mag lens
  mag.iaxb         = 0;            // axial magnetic flux densities (0 = off)

  param.icat       = 'n';          // char specifying if cathode parameters
                                   // are deefined ('n' = none)
  param.electron   = 'n';          // char specifying electron emission ('n' = none)
  param.gion       = 'n';          // char specifying gas ion emission ('n' = none)
  param.lmis       = 'n';          // char specifying liquid metal ion emission ('n' = none)

  param.units      = 'm';          // char specifying units ('m' = millimetres)
  param.joutput    = 1;            // flag specifying the cathode emission
                                   // current density distribution to be output

  param.sc         = 't';          // char specifying method to compute
                                   // space charge effect
                                   // ('t' = flow tube method)
                                   // ('m' = direct mesh method)

  param.lp         = 'l';          // char specifying space charge effect
                                   // ('l' = laplace and 'p' = poisson)
  param.ltm        = 15;           // number of trajectories
  param.dt         = 0.33;         // time step factor
  param.iterm      = 10000;        //maximum permitted number of iterations
  param.epsc       = 0.002;        // current accuracy
  param.epst       = 0.002;        // trajectory accuracy

  param.pedge      = 0.99;         // definition of emission edge
  param.epsv       = 1.e-11;       // iccg accuracy
  param.sktm       = sqrt(constant.k*cathode.tc[1]/constant.m);
                                   // sqrt(kt/m)
  param.dv         = param.sktm*param.sktm/param.eta;
                                   // most probable thermal energy spread

  lmis.h           = 2.72;         // heat of evaporation = 2.72 eV
  lmis.vi          = 6.0;          // ionisation potential = 6 eV
  lmis.t           = 303.0;        // temperature of LMIS emitter = 303 deg K
  lmis.w           = 4.1;          // work function = 4.1 eV
  lmis.coef        = 1.e12;        // lmis coefficient (A/m**2)
  lmis.cur         = 0.0;
  lmis.icoef       = 0;
  lmis.icur        = 0;
}


// **********************************************************************
// **********************************************************************


void set_keywords()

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
  strcpy( title.keywords[47], "cathode current density");
  strcpy( title.keywords[48], "mesh");
}


// **********************************************************************
// **********************************************************************


void check_spelling_of_keywords()

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while ( fgets( ctest0, 132, dat_file) != NULL)
  {
    ++line;
    reset_ctest( ctest, ctest0, 132);
    icheck = check_keywords( ctest, 1, 48);

    if ( strlen( ctest) == 0) continue;

    if ( icheck == 0)
    {
      printf ( "\nWrong spelling of Keyword at Line %d in .dat file\n",line);
      exit ( 1);
    }
    else if ( icheck == 48)  break;
  }

  if ( icheck != 48)
  error_message( "Keyword MESH has not been specified in .dat file");

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


void reset_ctest( char ctest[], char ctest0[], int k)

{
  int i, j, ispace = 0;

  // check if there are double slashes in the line
  // and remove the charaters afterwards

  for (i = 0; i < k; ++i)
  if ( ctest0[i] == '/' && ctest0[i+1] == '/')
  {
    ctest0[i] = '\0';
    for (j = i+1; j <= k; ++j)  ctest0[j] = ' ';
    break;
  }

  // set the number of spaces at the beginning of the line

  for (i = 0; i <= k; ++i)
  {
    ispace = i;
    if ( !isspace( ctest0[i])) break;
  }

  // remove spaces at the beginning of the line and change to lower case

  for (i = 0; i <= k-ispace; ++i)
    ctest[i] = (char)tolower( (int)ctest0[i+ispace]);
}


// **********************************************************************
// **********************************************************************


int check_keywords( char ctest[], int it1, int it2)

{
  int i, k = 0, length;

  // loop for each keyword and compare with ctest

  for (i = it1; i <= it2; ++i)
  {
    length = strlen( title.keywords[i]);
    if ( !strncmp( ctest, title.keywords[i], length))
    {
      k = i;
      break;
    }
  }

  return k;
}


// **********************************************************************
// **********************************************************************


void read_parameters_from_keywords()

{
  read_source_title();

  read_units();

  read_relativity();

  read_rotational_symmetry();

  read_planar_symmetry();

  read_with_axis();

  read_without_axis();

  check_symmetry_conditions();

  read_electrostatic_lens();

  read_cathode_parameters();

  read_gas_ion_emission();

  read_liquid_metal_ion_emission();

  read_magnetic_lens();

  read_space_charge();

  read_energy_spread();

  read_emission_edge_definition();

  read_iccg_accuracy();

  read_save_trajectories();

  read_exit_plane();

  read_entrance_plane();

  read_cathode_j_output();
}


// **********************************************************************
// **********************************************************************


void read_source_title()

{
  int  i, i1, it, ifound, length;
  char line[133];
  int  line_number = 0;

  // set title.titlee as a blank line

  title.titlee[0] = ' ';
  title.titlee[1] = '\n';

  // find a line starting with "title"

  ifound = find_line( dat_file, "title", line, &line_number, &it);

  if ( ifound)
  {
    length = strlen( line);

    // find first non-blank character

    for (i1 = it+1; i1 <= length; ++i1)
    if ( !isspace ( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    title.titlee[i-i1]        = line[i];
    title.titlee[length-i1+1] = '\n';
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_units for reading the basic unit is millimetres or microns
// the default vaule was mm


void read_units()

{
  int  i, i1, it, ifound, ifound1 = 0, length;
  char line[133], term[8];
  int  line_number = 0;

  // find a line starting with "units"

  ifound = find_line( dat_file, "units", line, &line_number, &it);

  if ( ifound == 0)
  {
    rewind( dat_file);
    ifound1 = find_line( dat_file, "unit", line, &line_number, &it);
  }

  if ( ifound || ifound1)
  {
    length = strlen(line);

    // find first non-blank character

    for (i1 = it+1; i1 <= length; ++i1)
    if ( !isspace( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower( (int)line[i]);

    if ( strncmp( term, "mm", 2) == 0)           param.units = 'm';
    else if ( strncmp( term, "micron", 6) == 0)  param.units = 'u';
    else error_message( "UNIT can only be specifies as mm or microns");
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_relativity for reading if the relativistic effect is on or off
// the default value was on


void read_relativity()

{
  int  i, i1, it, ifound, length;
  char line[133], term[5];
  int  line_number = 0;

  // find a line starting with "relativity"

  ifound = find_line( dat_file, "relativity", line, &line_number, &it);

  if ( ifound)
  {
    length = strlen( line);

    // find first non-blank character

    for (i1 = it+1; i1 <= length; ++i1)
    if ( !isspace( (int)line[i1])) break;

    if ( length-i1 < 3 || length-i1 > 4)
    error_message( "RELATIVITY can only be specifies as ON or OFF");

    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower( (int)line[i]);

    term[3]  = '\0';
    if ( strcmp( term, "off") == 0) param.eps0 = 0.0;
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_rotational_symmetry for reading if this is a rotational symmetric system 
// the default vaule was rotational symmetry


void read_rotational_symmetry()

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  // find a line starting with " rotational symmetry"

  ifound = find_line( dat_file, " rotational symmetry", line, &line_number, &it);

  if ( ifound)  param.sym = 1;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_planar_symmetry for reading if this is a planar symmetric system
// the default vaule was rotational symmetry


void read_planar_symmetry()

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  // find a line starting with "planar symmetry"

  ifound = find_line( dat_file, "planar symmetry", line, &line_number, &it);

  if ( ifound)  param.sym = 0;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_with_axis for reading if a system is with a symmetry axis
// the default value was with axis


void read_with_axis()

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  // find a line starting with "with axis"

  ifound = find_line( dat_file, "with axis", line, &line_number, &it);

  if ( ifound)  param.axis = 1;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_without_axis for reading if a system is without a symmetry axis
// the default value was with axis


void read_without_axis()

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  // find a line starting with "without axis"

  ifound = find_line( dat_file, "without axis", line, &line_number, &it);

  if ( ifound)  param.axis = 0;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


//  check_symmetry_conditions checks that a valid combination of symmetry
//  conditions have been specified. The following combinations are permitted:

//   (1)  rotational symmetry, with axis
//   (2)  planar symmetry, with axis
//   (3)  planar symmetry, without axis.


void check_symmetry_conditions()

{
  if ( param.sym == 1  &&  param.axis == 1)  return;
  if ( param.sym == 0  &&  param.axis == 1)  return;
  if ( param.sym == 0  &&  param.axis == 0)  return;

  error_message( "\"Without axis\" not permitted with \"Rotational symmetry\"");
}  


// **********************************************************************
// **********************************************************************


// read_electrostatic_lens for reading if this system is a lens
// the default vaule was source


void read_electrostatic_lens()

{
  int  it, ifound, istart, iend, length, i, i1;
  char line[133];
  int  line_number = 0;

  // find a line starting with "electrostatic lens"

  ifound = find_line( dat_file, "electrostatic lens", line, &line_number, &it);

  if ( ifound)
  {
    param.el = 1;

    length = strlen( line);
    for (i = 1; i <= length; ++i)
    if ( isalpha( line[i]))
    {
      i1 = i + 18;
      break;
    } 

    if ( length > i1 + 1)
    {
      for (i = length; i > i1; --i)
      {
        iend = i;
        if ( isalpha(line[i]) || isdigit(line[i])) break;
      }

      for (i = iend; i > i1; --i)
      {
        istart = i;
        if ( isspace( line[i]))
        {
          ++istart;
          break;
        }
      }
      strcpy( title.roote, line+istart);
      title.roote[iend-istart+1] = '\0';
    }
    else title.roote[0] = '\0';
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


void read_cathode_parameters()

{
  int    i, i1, it, it0, it1, it2, it3, it4, ifound, ifound0, ifound1, ifound2,
         ifound3, ifound4, nindex0, nindex1, nindex2, nindex3, nindex4, nread;
  int    num = 0, l, n, ic1[NCAT+1], ic2[NCAT+1], icx[NCAT+1], n0[NCAT+1],
         l0 = 1, ic0, line_number = 0, ln0, nvalues;
  char   line[133];
  double value[50], tc[NCAT+1], w[NCAT+1], a[NCAT+1], cjab[NCAT+1];

  // find a line starting with "cathode"

  ifound = find_line(dat_file, "cathode", line, &line_number, &it);

  if ( ifound)
  {
    param.icat     = 'y';
    param.electron = 'y';

    if ( param.el) error_message
    ( "Cathode parameters cannot be specified in Electrostatic Lens System");

    do
    {
      // find a line starting with "region"
      // the default value was one region containing whole left boundary

      ifound0 = find_line( dat_file, "region", line, &line_number, &it0);

      nindex0 = 0;
      nvalues = 0;
      if ( ifound0)
      {
        ++num;
        if ( num > NCAT) error_message( "Too many cathode regions");

        ln0 = line_number;

        if ( num == 1)
        {
          ic1[1] = 1;
          ic2[1] = arrd.imax;
        }

        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf( line+it0+nindex0, "%lg%n", &value[i], &i1);
          if ( nread < 1) break;
          nindex0 += i1;
          ++nvalues;
        }

        if ( (num == 1 && nvalues != 0 && nvalues != 2) || (num > 1 && nvalues != 2))
          error_message( "REGION should be specified by two integers");

        if ( nvalues == 2)
        {
          ic1[num] = (int)value[1];
          ic2[num] = (int)value[2];
        }

        tc[num]   = tc[num-1];
        w[num]    = w[num-1];
        a[num]    = a[num-1];
        cjab[num] = 0.0;

        // find a line starting with "temperature"
        // the default value was 300 degrees K

        rewind( dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line( dat_file, value);
        line_number = ln0;

        ifound1 = find_line( dat_file, "temperature", line, &line_number, &it1);

        nindex1 = 0;
        nvalues = 0;
        if ( ifound1)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf( line+it1+nindex1, "%lg%n", &value[i], &i1);
            if ( nread < 1) break;
            nindex1 += i1;
            ++nvalues;
          }
          if ( nvalues != 1)
            error_message( "TEMPERATURE should be specified by one parameter");
          tc[num] = value[1];
        }

        // find a line starting with "work function"
        // the default value was 4.5 eV

        rewind( dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line( dat_file, value);
        line_number = ln0;

        ifound2 = find_line( dat_file, "work function", line, &line_number, &it2);

        nindex2 = 0;
        nvalues = 0;
        if ( ifound2)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf( line+it2+nindex2, "%lg%n", &value[i], &i1);
            if ( nread < 1) break;
            nindex2 += i1;
            ++nvalues;
          }
          if ( nvalues != 1)
            error_message( "WORK FUNCTION should be specified by one parameter");
          w[num] = value[1];
        }

        // find a line starting with "richardson constant"
        // the default value was 60 A/cm2

        rewind( dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line( dat_file, value);
        line_number = ln0;

        ifound3 = find_line( dat_file, "richardson constant", line, &line_number, &it3);

        nindex3 = 0;
        nvalues = 0;
        if ( ifound3)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf( line+it3+nindex3, "%lg%n", &value[i], &i1);
            if ( nread < 1) break;
            nindex3 += i1;
            ++nvalues;
          }
          if ( nvalues != 1)
            error_message( "RICHARDSON CONSTANT should be specified by one parameter");
          a[num] = 1.e4*value[1];
        }

        // find a line starting with "emission ability"

        rewind ( dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line( dat_file, value);
        line_number = ln0;

        ifound4 = find_line( dat_file, "emission ability", line, &line_number, &it4);

        nindex4 = 0;
        nvalues = 0;
        if ( ifound4)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf( line+it4+nindex4, "%lg%n", &value[i], &i1);
            if ( nread < 1) break;
            nindex4 += i1;
            ++nvalues;
          }
          if ( nvalues != 1)
            error_message( "EMISSION ABILITY should be specified by one parameter");
          cjab[num] = 1.e4*value[1];
        }

        rewind( dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line( dat_file, value);
        line_number = ln0;
      }
    }
    while ( ifound0);
  }

  // when num > 0, rearrange the region according to the mesh number order

  if ( num > 0)
  {
    cathode.num = num;

    for (n = 1; n <= num; ++n) icx[n] = ic2[n];

    for (n = 1; n <= num; ++n)
    {
      ic0 = 0;
      for (l = 1; l <= num; ++l)
      if ( ic0 < icx[l])
      {
        ic0 = icx[l];
        l0  = l;
      }

      n0[n]   = l0;
      icx[l0] = 0;
    }

    for (n = 1; n <= num; ++n)
    {
      cathode.tc[n]    = tc[n0[n]];
      cathode.w[n]     = w[n0[n]];
      cathode.a[n]     = a[n0[n]];
      cathode.cjab[n]  = cjab[n0[n]];
      cathode.it[n][1] = 2*ic1[n0[n]] - 1;
      cathode.it[n][2] = 2*ic2[n0[n]] - 1;
    }

    param.sktm = sqrt( constant.k*cathode.tc[1]/constant.m);
    param.dv   = param.sktm*param.sktm/param.eta;
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_gas_ion_emission for reading the parameters of gas ion emission
// the default value was none


void read_gas_ion_emission()

{
  int    i, i1, it, ifound0, ifound1 = 0, nread, nindex;
  char   line[133];
  int    line_number = 0, nvalues;
  double value[5], c;

  // find a line starting with "gas ion emission"

  ifound0 = find_line( dat_file, "gas ion emission", line, &line_number, &it);

  if ( ifound0 == 0)
  {
    rewind ( dat_file);
    ifound1 = find_line( dat_file, "ion emission", line, &line_number, &it);
  }

  if ( ifound0 || ifound1)
  {
    if ( param.el) error_message
    ( "Gas Ion Emission parameters cannot be specified in Electrostatic Lens System");

    if ( param.icat == 'n') error_message
    ( "Gas Ion Emission needs specification of CAHTODE parameters");

    nvalues = 0;
    nindex  = 0;
    for (i = 1; i <= 4; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if ( nvalues < 4)
    error_message( "GAS ION EMISSION should be specified by 4 parameters");

    param.gion     = 'y';
    param.electron = 'n';
    param.eion     = value[1];
    param.mion     = value[2];

    constant.e    *= param.eion;
    constant.m    *= 1836.0 * param.mion;
    param.aion    = value[3];
    param.vion    = value[4];
    param.eta     = constant.e / constant.m;
    c             = 2.99792458e8;
    param.eps0    = param.eta / (2.0*c*c);
    param.sktm    = sqrt(constant.k*cathode.tc[1]/constant.m);
    param.dv      = param.sktm*param.sktm/param.eta;
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_liquid_metal_ion_emission for reading the parameters of lmis
// the default value was none


void read_liquid_metal_ion_emission()

{
  int    i, i1, it, it0, it1, it2, it3, it4, it5, it6, it7, it8;
  int    ifound, ifound0, ifound1, ifound2, ifound3,
         ifound4, ifound5, ifound6, ifound7, ifound8, nread, nindex;
  char   line[133];
  int    line_number = 0, lm, nvalues;
  double value[5], c;

  // find a line starting with "liquid metal ion emission"

  ifound = find_line
           ( dat_file, "liquid metal ion emission", line, &line_number, &it);

  if ( ifound)
  {
    param.lmis = 'y';
    lm = line_number;

    if ( param.icat == 'y') error_message
    ( "Liquid Metal Ion Emission conflict with Electron or Gas Ion Emission");

    if ( param.gion == 'y') error_message
    ( "Liquid Metal Ion Emission conflict with Gas Ion Emission");

    if ( param.sym == 0) error_message
    ( "Liquid metal ion emission source cannot be a planar symmetrical system");

    // find a line starting with "mass"

    ifound0 = find_line( dat_file, "mass", line, &line_number, &it0);

    nindex  = 0;
    nvalues = 0;

    if ( ifound0)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it0+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "MASS should be specified by one value");
      if ( value[1] < 1.0) error_message
                           ( "MASS should be greater than 1");
      param.mion  = value[1];
    }

    // find a line starting with "charge"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    ifound1 = find_line( dat_file, "charge", line, &line_number, &it1);

    nindex  = 0;
    nvalues = 0;

    if ( ifound1)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it1+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "CHARGE should be specified by one value");
      if ( value[1] < 1.0) error_message
                           ( "CHARGE should be greater than 1");
      param.eion  = value[1];
    }

    // find a line starting with "ionisation potential"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    ifound2 = find_line( dat_file, "ionisation potential", line, &line_number, &it2);

    nindex  = 0;
    nvalues = 0;

    if ( ifound2)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it2+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "IONISATION POTENTIAL should be specified by one value");
      lmis.vi = value[1];
    }
    else
    {
      rewind( dat_file);
      for (i = 1; i <= lm; ++i)
      read_line( dat_file, value);

      // find a line starting with "ionization potential"

      ifound3 = find_line( dat_file, "ionization potential", line, &line_number, &it3);

      nindex  = 0;
      nvalues = 0;

      if ( ifound3)
      {
        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf( line+it3+nindex, "%lg%n", &value[i], &i1);
          if ( nread < 1) break;
          nindex += i1;
          ++nvalues;
        }
    
        if ( nvalues != 1)  error_message
                            ( "IONIZATION POTENTIAL should be specified by one value");
        lmis.vi = value[1];
      }
    }

    // find a line starting with "temperature"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    ifound4 = find_line( dat_file, "temperature", line, &line_number, &it4);

    nindex  = 0;
    nvalues = 0;

    if ( ifound4)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it4+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "TEMPERATURE should be specified by one value");
      lmis.t = value[1];
    }

    // find a line starting with "work function"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    ifound5 = find_line( dat_file, "work function", line, &line_number, &it5);

    nindex  = 0;
    nvalues = 0;

    if ( ifound5)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it5+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "WORK FUNCTION should be specified by one value");
      lmis.w = value[1];
    }

    // find a line starting with "heat of evaporation"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    ifound6 = find_line( dat_file, "heat of evaporation", line, &line_number, &it6);

    nindex  = 0;
    nvalues = 0;

    if ( ifound6)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it6+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "HEAT OF VAPORATION should be specified by one value");
      lmis.h = value[1];
    }

    // find a line starting with "lmis coefficient"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    lmis.icoef = 0;
    ifound7 = find_line( dat_file, "lmis coefficient", line, &line_number, &it7);

    nindex  = 0;
    nvalues = 0;

    if ( ifound7)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it7+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "LMIS COEFFICIENT should be specified by one value");
      lmis.coef  = 1.e4*value[1];
      lmis.icoef = 1;
    }

    // find a line starting with "emission current"

    rewind( dat_file);
    for (i = 1; i <= lm; ++i)
    read_line( dat_file, value);

    lmis.icur = 0;
    ifound8 = find_line( dat_file, "emission current", line, &line_number, &it8);

    nindex  = 0;
    nvalues = 0;

    if ( ifound8)
    {

      if ( lmis.icoef) error_message
        ( "LMIS Coefficient and Emission Current cannot be both specified");

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it8+nindex, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if ( nvalues != 1)  error_message
                          ( "EMISSION CURRENT should be specified by one value");
      lmis.cur  = 1.e-6*value[1];
      lmis.icur = 1;
    }

    if ( lmis.icoef == 0 && lmis.icur == 0)
    error_message( "Either LMIS Coefficient or Emission Current not specified");

    // reset some parameters

    constant.e *= param.eion;
    constant.m *= 1836.0 * param.mion;
    c           = 2.99792458e8;
    param.eta   = constant.e / constant.m;
    param.eps0  = param.eta / (2.0*c*c);

    param.sktm  = 0.0;
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_magnetic_lens for reading if the magnetic lens exists
// and if it does set displacement and excitation of mag lens
// the default value was none


void read_magnetic_lens()

{
  int    i, i1, it, it1, it2, it3, ifound, ifound1, ifound2, ifound3,
         nindex1, nindex2, nread, length, istart, iend;
  char   line[133];
  int    line_number = 0, ln0, nvalues;
  double value[50];

  // find a line starting with "magnetic lens "

  ifound = find_line( dat_file, "magnetic lens", line, &line_number, &it);

  if ( ifound)
  {
    // for planar symmetry case, magnetic lens field is not allowed

    if ( param.sym == 0)
      error_message( "Program cannot handle planar source with magnetic lens");

    param.m = 1;

    length = strlen(line);
    for (i = 1; i <= length; ++i)
    if ( isalpha( line[i]))
    {
      i1 = i + 14;
      break;
    } 

    if ( length > i1 + 1)
    {
      for (i = length; i > i1; --i)
      {
        iend = i;
        if ( isalpha(line[i]) || isdigit(line[i])) break;
      }

      for (i = iend; i > i1; --i)
      {
        istart = i;
        if ( isspace( line[i]))
        {
          ++istart;
          break;
        }
      }
      strcpy( title.rootm, line+istart);
      title.rootm[iend-istart+1] = '\0';
    }
    else title.rootm[0] = '\0';

    // initialize zml and at

    mag.zml = 0.0;
    mag.at  = 0.0;

    ln0 = line_number;

    // find a line starting with "position"
    // the default value was zml = 0

    ifound1 = find_line( dat_file, "position", line, &line_number, &it1);

    nindex1 = 0;
    nvalues = 0;
    if ( ifound1)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it1+nindex1, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex1 += i1;
        ++nvalues;
      }

      if ( nvalues != 1)
      error_message( "POSITION should be specified by one value");

      mag.zml = ( param.units == 'u')
              ? 1.e-6*value[1] : 1.e-3*value[1];
    }

    // find a line starting with "excitation"
    // the default value was at = 0

    rewind( dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line( dat_file, value);
    line_number = ln0;

    ifound2 = find_line( dat_file, "excitation", line, &line_number, &it2);

    nindex2 = 0;
    nvalues = 0;
    if ( ifound2)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf( line+it2+nindex2, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex2 += i1;
        ++nvalues;
      }

      if ( nvalues != 1)
        error_message( "EXCITATION should be specified by one value");

      mag.at  = value[1];
    }

    // find a line starting with "axial flux densities"
    // the default value was iaxb = 0

    rewind( dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line( dat_file, value);
    line_number = ln0;

    ifound3 = find_line( dat_file, "axial flux densities", line, &line_number, &it3);

    if ( ifound3) mag.iaxb = 1;
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_space_charge for reading if the space charge effect is on or off
// the default value was off


void read_space_charge()

{
  int    i, i1, it, it1, it2, it3, it4, ifound, ifound1, ifound2, ifound3,
         ifound4, nindex1, nindex2, nindex3, nindex4, nread, length;
  int    line_number = 0, ln0, nvalues;
  char   line[133], term[8];
  double value[50];

  // find a line starting with "space charge"

  ifound = find_line( dat_file, "space charge", line, &line_number, &it);

  if ( ifound)
  {
    param.lp = 'p';

    length = strlen( line);

    // find first non-blank character

    for (i1 = it+1; i1 <= length; ++i1)
    if ( !isspace( (int)line[i1])) break;

    if ( length-i1 > 1)
    {
      for (i = i1; i <= length; ++i)
      term[i-i1] = (char)tolower( (int)line[i]);

      param.sc = ( term[0] == 'm') ? 'm' : 't';
    }
    else  param.sc = 't';

    ln0 = line_number;

    // find a line starting with "rays"
    // the default value was ltm = 15

    if ( param.el == 0)
    {

      ifound1 = find_line( dat_file, "rays", line, &line_number, &it1);

      nindex1 = 0;
      nvalues = 0;
      if ( ifound1)
      {
        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf( line+it1+nindex1, "%lg%n", &value[i], &i1);
          if ( nread < 1) break;
          nindex1 += i1;
          ++nvalues;
        }

        if ( nvalues != 1) 
          error_message( "RAYS should be specified by one value");

        param.ltm = (int)value[1];
      }
    }

    // find a line starting with "cycles"
    // the default value was iterm = 1000

    rewind( dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line( dat_file, value);
    line_number = ln0;

    ifound2 = find_line( dat_file, "cycles", line, &line_number, &it2);

    nindex2 = 0;
    nvalues = 0;
    if ( ifound2)
    {
      for (i = 1; i <= 2; ++i)
      {
         nread = sscanf( line+it2+nindex2, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex2 += i1;
        ++nvalues;
      }

      if ( nvalues != 1) 
        error_message( "CYCLES should be specified by one value");

      param.iterm = (int)value[1];
    }

    // find a line starting with "time step factor"
    // the default value was dt = 0.33

    rewind( dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line ( dat_file, value);
    line_number = ln0;

    ifound3 = find_line( dat_file, "time step factor", line, &line_number, &it3);

    nindex3 = 0;
    nvalues = 0;
    if ( ifound3)
    {
      for (i = 1; i <= 2; ++i)
      {
         nread = sscanf( line+it3+nindex3, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex3 += i1;
        ++nvalues;
      }

      if ( nvalues != 1) 
        error_message( "TIME STEP FACTOR should be specified by one value");

      param.dt = value[1];
    }

    // find a line starting with "convergence"
    // the default value was epsc = epst = 0.002

    rewind( dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line ( dat_file, value);
    line_number = ln0;

    ifound4 = find_line( dat_file, "convergence", line, &line_number, &it4);

    nindex4 = 0;
    nvalues = 0;
    if ( ifound4)
    {
      for (i = 1; i <= 2; ++i)
      {
         nread = sscanf( line+it4+nindex4, "%lg%n", &value[i], &i1);
        if ( nread < 1) break;
        nindex4 += i1;
        ++nvalues;
      }

      if ( nvalues != 1) 
        error_message( "CONVERGENCE should be specified by one value");

      param.epsc = param.epst = value[1];
    }
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_energy_spread for reading initial energy spread from the source
// the default value was the most probable thermal energy


void read_energy_spread()

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  // find a line starting with "energy spread"

  ifound = find_line( dat_file, "energy spread", line, &line_number, &it);

  if ( ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if ( nvalues < 1)
    error_message( "ENERGY SPREAD should be specified by one parameter");

    param.dv = value[1];
  }
  else if ( param.lmis == 'y')  error_message
       ( "ENERGY SPREAD should be specified for Liquid Metal Ion Emission");

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_emission_edge_definition for reading the definition of emission edge
// as the ratio (current in emission area / total current)
// the default value was 0.99


void read_emission_edge_definition()

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  // find a line starting with "emission edge definition"

  ifound = find_line( dat_file, "emission edge definition", line, &line_number, &it);

  if ( ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if ( nvalues < 1)
    error_message( "EMISSION EDGE DEFINITION should be specified by one parameter");

    param.pedge = value[1];
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_iccg_accuracy for reading the accuracy value for iccg iteration
// the default value was 1.e-11


void read_iccg_accuracy()

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  // find a line starting with "iccg accuracy"

  ifound = find_line( dat_file, "iccg accuracy", line, &line_number, &it);

  if ( ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if ( nvalues < 1)
    error_message( "ICCG ACCURACY should be specified by one parameter");

    param.epsv = value[1];
  }

  rewind( dat_file);
}
 

// **********************************************************************
// **********************************************************************


// read_save_trajectories for reading if the trajectories in computing
// space charge densities should be saved
// the default value was on


void read_save_trajectories()

{
  int  i, i1, it, ifound, length;
  char line[133], term[5];
  int  line_number = 0;

  if ( param.lp)
  {
    // find a line starting with "save trajectories"

    ifound = find_line( dat_file, "save trajectories", line, &line_number, &it);

    if ( ifound)
    {
      length = strlen( line);

      // find first non-blank character

      for (i1 = it+1; i1 <= length; ++i1)
      if ( !isspace( (int)line[i1])) break;

      if (length-i1 < 3 || length-i1 > 4)
      error_message( "SAVE TRAJECTORIES can only be specifies as ON or OFF");
      for (i = i1; i <= length; ++i)
      term[i-i1] = (char)tolower( (int)line[i]);

      param.st = ( strncmp( term, "on", 2) == 0) ? 1 : 0;
    }

    rewind( dat_file);
  }
  else param.st = 0;
}


// **********************************************************************
// **********************************************************************


// read_exit_plane for reading the position of exit plane


void read_exit_plane()

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  // find a line starting with "exit plane"

  ifound = find_line( dat_file, "exit plane", line, &line_number, &it);

  if ( ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if ( nvalues < 1)
    error_message( "EXIT PLANE should be specified by one parameter");

    ray.zexread = ( param.units == 'm') 
                ? 1.e-3*value[1] : 1.e-6*value[1];
  }
  else  ray.zexread = 1.e8;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// read_entrance_plane for reading the position of entrance plane

void read_entrance_plane()

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  // find a line starting with "entrance plane"

  ifound = find_line( dat_file, "entrance plane", line, &line_number, &it);

  if ( ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf( line+it+nindex, "%lg%n", &value[i], &i1);
      if ( nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if ( nvalues < 1)
    error_message( "ENTRANCE PLANE should be specified by one parameter");

    ray.zenread = ( param.units == 'm') 
                ? 1.e-3*value[1] : 1.e-6*value[1];
  }
  else  ray.zenread = -1.e8;

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


void read_cathode_j_output()

{
  int  i, i1, it, ifound, length;
  char line[133], term[8];
  int  line_number = 0;

  // find a line starting with "cathode current density"

  ifound = find_line( dat_file, "cathode current density", line, &line_number, &it);

  if ( ifound)
  {
    length = strlen(line);

    // find first non-blank character

    for (i1 = it+1; i1 <= length; ++i1)
    if ( !isspace( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower( (int)line[i]);

    if ( strncmp( term, "on", 2) == 0)        param.joutput = 1;
    else if ( strncmp( term, "off", 3) == 0)  param.joutput = 0;
    else error_message
         ( "CATHODE CURRENT DENSITY can only be specifies as on or off");
  }

  rewind( dat_file);
}


// **********************************************************************
// **********************************************************************


// set_source_array_dimensions for setting the array dimensions
// from input data file dat_file

void set_source_array_dimensions()

{
  int    n, nm, nvalues, line_number = 0;
  double factor, value[250];
  int    it, ifound, ifound1;
  char   line[133];

  // find a line starting with "mesh"

  ifound = find_line( dat_file, "mesh", line, &line_number, &it);
  if ( ifound == 0) error_message( "Keyword <<Mesh>> has not been specified");

  // read maximum mesh line number jmax in z direction

  nvalues   = read_line( dat_file, value);
  arrd.jmax = (int)value[nvalues];

  // read maximum mesh line number imax in r direction

  while ( 1)
  {
    nvalues = read_line( dat_file, value);
    if ( nvalues == 0) break;
    arrd.imax = (int)value[1];
  }

  rewind( dat_file);

  // set some relevant array dimensions

  arrd.imm  = 2*arrd.imax - 1; /* maximum mesh point number in r direction */
  arrd.jmm  = 2*arrd.jmax - 1; /* maximun mesh point number in z direction */
  arrd.ijm  = arrd.imax*arrd.jmax;  /* maximum total mesh line number */
  arrd.ijmm = arrd.imm*arrd.jmm;    /* maximum total mesh point number */

  // reset space charge method (param.sc) to direct mesh method
  // if it is a hollow beam source and the flow tube method is preset

  if ( param.sc == 't' && cathode.it[1][2] < arrd.imm)  param.sc = 'm';

  // set number of rays

  if ( param.sc == 't') arrd.lmax = param.ltm;
  else
  {
    nm = 0;
    for (n = 1; n <= cathode.num; ++n)
      nm += cathode.it[n][2]-cathode.it[n][1];

    factor = (double)param.ltm/(double)nm;

    if ( factor <= 1.25)     arrd.kk = 1;
    else if ( factor <= 2.5) arrd.kk = 2;
    else                     arrd.kk = 4;
  
    arrd.lmax = arrd.kk*nm;
  }

  // if it is a lens, input root filename for previous source or lens

  if ( param.el && param.lp == 'p')
  {
    if ( title.roote[0] == '\0')
    {
      printf( "\nEnter Root Filename of Previous Source or Lens:   ");

      gets( title.roote);
    }

    printf( "\nOpening files:\n\n");
    gfcs_file = open_one_file( title.roote, "fcs", "r");
    printf( "\n");

    // find line starting with "thermal" in gfcs_file

    ifound1 = find_line( gfcs_file, "thermal", line, &line_number, &it);

    if ( ifound1)
    {
      read_line( gfcs_file, value);
      arrd.lmax = 0;
      while ( 1)
      {
        nvalues = read_line( gfcs_file, value);
        if ( nvalues != 5) break;
        ++arrd.lmax;
      }
      param.ltm = arrd.lmax;
      rewind( gfcs_file);
    }
    else
    error_message( "Wrong ray data in the previous source or lens file .fcs");
  }
}


// **********************************************************************
// **********************************************************************


int find_line( FILE *fp, char key_word[31], char line[], int *line_number,
    int *it)

{
  int  i, ifound = 0, length, ispace = 0;
  char word[133];

  // check the length of keyword

  length = strlen( key_word);

  if ( length > 30)  error_message( "Keyword too long");
  else  *it = length;

  // find the line with keyword and set line number

  while ( fgets( line, 132, fp) != NULL)
  {
    *line_number += 1;

    for (i = 0; i <= 132; ++i)
    {
      ispace = i;
      if ( !isspace( line[i])) break;
    }

    for (i = 0; i < length; ++i) word[i] = (char)tolower( line[i+ispace]);

    // when this line is found, set ifound = 1

    if ( !strncmp( key_word, word, length))
    {
      *it += ispace;
      ifound = 1;
      break;
    }
  }

  if ( ifound)  return( 1);
  else          return( 0);
}


// **********************************************************************
// **********************************************************************


// read_line for reading the next line of data

// inputs:   unit = unit number

// outputs:  value[1...nvalues] = data values read
//           return value       = number of data values read


int read_line( FILE *unit, double value[])

{
  char a[250];
  int  nvalues, nindex, k, nread;
  int  nc;

  // read next line of data from unit into array a

  fgets( a, 250, unit);

  // read data values into (value[k], k = 1, nvalues)

  nvalues = 0;
  nindex  = 0;
  for (k = 1; k < 250; ++k)
  {   
    nread = sscanf( a+nindex, "%lg%n", &value[k], &nc);
    if ( nread < 1) break;
    nindex += nc;
    ++nvalues;
  }
  return nvalues;
}


// **********************************************************************
// **********************************************************************


// error_message for writing an error message and terminating the program

void error_message( char s[])

{
  printf( "\nError - ");
  printf( s);
  printf( "\n");
  exit ( 1);
}


// **********************************************************************
// **********************************************************************


// allocate_source_memory for allocating memory dynamically for source arrays


void allocate_source_memory()

{
  int i;

  printf ("Allocating memory for arrays\n");

  // arrays related to the emission on the cathode

  cathode.arc  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.rc   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.vqc  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.rcc  = new_double_vector( 0, arrd.imm+1);
  cathode.ec   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.ec0  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.dec  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.vc   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.vc0  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.dvc  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.hc   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.cj   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.cj0  = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.ci   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.si   = new_double_vector( 0, cathode.kt*arrd.imm+1);
  cathode.sis  = new_double_vector( 0, cathode.kt*arrd.imm+1);

  cathode.iqc  = new_int_vector( 0, cathode.kt*arrd.imm+1);
  cathode.kst  = new_int_vector( 0, cathode.kt*arrd.imm+1);
  cathode.type = new_char_vector( 0, cathode.kt*arrd.imm+1);

  // arrays related to the mesh of the source

  mesh.z   = new_double_vector( 0, arrd.ijm+1);
  mesh.r   = new_double_vector( 0, arrd.ijm+1);
  mesh.rcz = new_double_vector( 0, arrd.ijm+1);
  mesh.rcr = new_double_vector( 0, arrd.ijm+1);

  ele.z    = new_double_vector( 0, arrd.ijmm+1);
  ele.r    = new_double_vector( 0, arrd.ijmm+1);
  ele.epsr = new_double_vector( 0, arrd.ijm+1);

  // arrays related to the potential distributiion of the source

  ele.v    = new_double_vector( 0, arrd.ijmm+1);
  ele.v0   = new_double_vector( 0, arrd.ijmm+1);
  ele.vsp  = new_double_vector( 0, arrd.ijmm+1);
  ele.vrel = new_double_vector( 0, arrd.ijmm+1);

  // arrays related to the mapping coefficients of the source

  ele.amap = new_double_vector( 0, arrd.ijm*NPTS+1);
  ele.bmap = new_double_vector( 0, arrd.ijm*NPTS+1);
  ele.duv  = new_double_vector( 0, arrd.ijm*NPDS+1);

  // arrays related to the flags of the source

  ele.eflag = new_char_vector( 0, arrd.ijmm+1);
  ele.fflag = new_char_vector( 0, arrd.ijm+1);
  ele.iflag = new_int_vector( 0, arrd.ijm+1);

  // arrays related to the finite element coefficients of the source

  ele.f     = new_double_vector( 0, arrd.ijm*NFES+1);
  ele.p     = new_double_vector( 0, arrd.ijmm*NPTS+1);
  ele.c     = new_double_vector( 0, arrd.ijmm+1);
  ele.c0    = new_double_vector( 0, arrd.ijmm+1);

  // arrays related to the computation of space charge density distribution

  ele.rho   = new_double_vector( 0, arrd.ijm+1);
  ele.q     = new_double_vector( 0, arrd.ijm*NPTS+1);
  ele.area  = new_double_vector( 0, arrd.ijm+1);
  ele.vol   = new_double_vector( 0, arrd.ijm+1);
  ele.zcr   = new_double_vector( 0, arrd.jmax+1);
  ele.rcr   = new_double_vector( 0, arrd.jmax+1);
  ele.scr   = new_double_vector( 0, arrd.jmax+1);
  ele.zcr0  = new_double_vector( 0, arrd.jmax+1);
  ele.rcr0  = new_double_vector( 0, arrd.jmax+1);
  ele.scr0  = new_double_vector( 0, arrd.jmax+1);

  ele.icr   = new_int_vector( 0, arrd.jmax+1);
  ele.icr0  = new_int_vector( 0, arrd.jmax+1);
 
  // arrays related to the boundary conditions of the source

  ele.vl    = new_double_vector( 0, arrd.imm+1);
  ele.vo    = new_double_vector( 0, arrd.jmm+1);
  ele.vr    = new_double_vector( 0, arrd.imm+1);

  // arrays related to the source mesh numbers for initial rays

  ele.iqi   = new_int_vector( 0, arrd.lmax+1);
  ele.jqi   = new_int_vector( 0, arrd.lmax+1);

  // arrays related to the parameters for gaussian quadrature

  gauss.xg  = new_double_vector( 0, NG+1);
  gauss.pp  = new_double_vector( 0, NP+1);
  gauss.qq  = new_double_vector( 0, NP+1);
  gauss.ss  = new_double_vector( 0, NP+1);
  gauss.tt  = new_double_vector( 0, MNLG+1);
  gauss.ww  = new_double_vector( 0, MNG+1);

  // arrays related to the ray tracing in computing the space charge densities

  ray.zint  = new_double_vector( 0, arrd.lmax+1);
  ray.rint  = new_double_vector( 0, arrd.lmax+1);
  ray.sint  = new_double_vector( 0, arrd.lmax+1);
  ray.zct   = new_double_vector( 0, arrd.lmax+1);
  ray.rct   = new_double_vector( 0, arrd.lmax+1);
  ray.ci    = new_double_vector( 0, arrd.lmax+1);
  ray.cj    = new_double_vector( 0, arrd.lmax+1);
  ray.kst   = new_int_vector( 0, arrd.lmax+1);
  ray.kexit = new_int_vector( 0, arrd.lmax+1);
  ray.temi  = new_char_vector( 0, arrd.lmax+1);
  ray.sem   = new_double_vector( 0, arrd.imm+1);

  ray.xqi   = new_double_vector( 0, arrd.lmax+1);
  ray.yqi   = new_double_vector( 0, arrd.lmax+1);
  ray.zqi   = new_double_vector( 0, arrd.lmax+1);
  ray.xdi   = new_double_vector( 0, arrd.lmax+1);
  ray.ydi   = new_double_vector( 0, arrd.lmax+1);
  ray.zdi   = new_double_vector( 0, arrd.lmax+1);

  for (i = 0; i <= 4; ++i)
    ray.out[i] = new_double_vector( 0, arrd.lmax+1);

  ray.sigma  = new_double_vector( 0, arrd.jmm+1);
  ray.ren    = new_double_vector( 0, arrd.jmm+1);
  ray.renold = new_double_vector( 0, arrd.jmm+1);
}


// **********************************************************************
// **********************************************************************


int *new_int_vector( int nl, int nh)

{
  int *p;

  p = (int *)malloc( (nh-nl+1)*sizeof(int) );
  if ( p == NULL)
  {
    printf( "Out of memory while setting new int vector\n");
    exit( 1);
  }

  return p-nl;
}


// **********************************************************************
// **********************************************************************


void delete_int_vector( int *p, int nl)

{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


double *new_double_vector( int nl, int nh)

{
  double *p;

  p = (double *)malloc( (nh-nl+1)*sizeof(double) );
  if ( p == NULL)
  {
    printf( "Out of memory while setting new double vector\n");
    exit( 1);
  }

  return p-nl;
}


// **********************************************************************
// **********************************************************************


void delete_double_vector( double *p, int nl)

{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


char *new_char_vector( int nl, int nh)

{
  char *p;

  p = (char *)malloc( (nh-nl+1)*sizeof(char) );
  if ( p == NULL)
  {
    printf( "Out of memory while setting new char vector\n");
    exit( 1);
  }

  return p-nl;
}


// **********************************************************************
// **********************************************************************


void delete_char_vector( char *p, int nl)

{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


void read_electrostatic_source_data()

{
  int jmax;

  read_source_mesh_data();

  read_electrode_data();

  read_boundary_potentials();

  // if space charge is on, open file to store the trajectoies at exit plane

  if ( param.lp == 'p')
  {
    printf( "\n");
    fcs_file = open_one_file( param.root, "fcs", "w");

    // if save trajectories on, set maximum permisible step number ray.nstep

    if ( param.st)
    {
      jmax      = ( param.m && mag.iaxb == 0) ? ele.jl+mag.jl : ele.jl;
      ray.nstep = (int)(10./param.dt)*jmax;
    }
  }
}


// **********************************************************************
// **********************************************************************


// read_source_mesh_data for reading the source mesh data from dat_file

// ncolumn = number of columns in mesh data table
// nrow    = number of rows    in mesh data talbe
// z[]     = z coordinates at each mesh point
// r[]     = r coordinates at each mesh point
// il      = number of mesh lines in r direction
// jl      = number of mesh lines in z direction
// ip      = number of mesh points in r direction
// jp      = number of mesh points in z direction
// m[]     = principal mesh line numbers in z direction
// n[]     = principal mesh line numbers in r direction


void read_source_mesh_data()

{
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, ipjp, iaxis, i1, i2, ii;
  int    line_number = 0, *m, *n, *m2, *n2, ncur;
  double rc, zc0, zc, signrc, zcat;
  int    ifound, it;
  char   line[133];

  // allocate arrays m, n, m2, n2

  m   = new_int_vector( 0, arrd.jmax+1);
  n   = new_int_vector( 0, arrd.imax+1);
  m2  = new_int_vector( 0, arrd.jmax+1);
  n2  = new_int_vector( 0, arrd.imax+1);

  // find a line starting with "mesh"

  ifound = find_line( dat_file, "mesh", line, &line_number, &it);

  if ( !ifound)  error_message( "cannot find MESH as the beginning of FE mesh tables");

  // read mesh.z[] = z-coordinates at principal mesh points

  read_one_table_data( mesh.z,  m,  n,  &ncolumn,  &nrow, dat_file,
                       arrd.imax, arrd.jmax);

  // read mesh.r[] = r-coordinates at principal mesh points

  read_one_table_data( mesh.r, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax,arrd.jmax);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // read mesh.rcz[] = radii of curv. in z at principal mesh points

  read_one_table_data( mesh.rcz, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // read mesh.rcr[] = radii of curv. in r at principal mesh points

  read_one_table_data( mesh.rcr, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // check and reset values of mesh.z and mesh.r near the axis,
  // when rcz near the axis != 0

  for (j = 1; j <= ncolumn; ++j)
  {
    iaxis = (j-1)*arrd.imax + nrow;  
    rc    = mesh.rcz[iaxis-1];   // radius of curvature
    if ( rc != 0.0)
    {
      if ( j == 1) zc0  = mesh.z[iaxis] - rc; // z position of radius of curvature
      signrc = ( rc > 0.0) ? 1.0 : -1.0;

      // reset z and r coordinates on one principal line above the axis
      // to make sure this point is exactly on the circle

      zc = mesh.z[iaxis] - rc; // z position of radius of curvature

      if ( fabs(zc-zc0) < 0.05*fabs(rc))
      {
        if ( mesh.r[iaxis-1] > fabs(rc)) mesh.r[iaxis-1] = fabs(rc);
        mesh.z[iaxis-1] = zc0 + sqrt( rc*rc - mesh.r[iaxis-1]*mesh.r[iaxis-1])
                        * signrc;
      }
    }
  }

  // set number of finite elements in z and r directions

  ele.il = n[nrow]    - 1;
  ele.jl = m[ncolumn] - 1;

  if ( ele.il > arrd.imax)
     error_message ( "Too many mesh lines in r direction");
  if ( ele.jl > arrd.jmax)
     error_message ( "Too many mesh lines in z direction");

  // set number of mesh points in z and r directions

  ele.ip = 2*ele.il + 1;
  ele.jp = 2*ele.jl + 1;

  // set ncur for the row number inside emission area

  ncur = nrow;
  zcat = -1.e6;
  for (k = 1; k <= cathode.num; ++k)
  for (i = 1; i <= nrow; ++i)
  if (n[i] >= (cathode.it[k][1]+1)/2 && n[i] <= (cathode.it[k][2]+1)/2)
  {
    if ( mesh.rcz[i] > 0.0 && zcat < mesh.z[i])
    {
      zcat = mesh.z[i];
      ncur = i+1;
    }
  }

  // set z and r coordinates for each principal block of the mesh

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
  set_source_z_and_r_coordinates( m, n, i, j, ncur);

  // compact coordinate values in z[] and r[]

  compact_coordinate_values( ele.z, ele.ip, ele.jp, arrd.imm);
  compact_coordinate_values( ele.r, ele.ip, ele.jp, arrd.imm);

  // shift r-coordinates so that they are all positive

  shift_r_coordinates();

  // set r coordinates at the axis exactly to zero

  ipjp = ele.ip*ele.jp;
  for (i = ele.ip; i <= ipjp; i += ele.ip)  ele.r[i] = 0.0;

  // set cathode.rcc = radii of curvature at each mesh point on cathode surface

  for (i = 1; i < nrow; ++i)
  {
    i1 = 2*n[i] - 1;
    i2 = 2*n[i+1] - 1;
    for (ii = i1; ii < i2; ++ii)  cathode.rcc[ii] = mesh.rcz[i];
  }
  cathode.rcc[ele.ip] = mesh.rcz[nrow-1];

  // set zent = entrance plane

  ray.zent = (ray.zenread < -1.e7) ? ele.z[ele.ip] : ray.zenread;

  // for liquid metal ion emission set emission region of cathode

  if ( param.lmis == 'y')
  {
    cathode.num = 1;
    for (i = 1; i < ele.ip; ++i)
    if ( ele.r[i] > ele.r[i+1])
    {
      cathode.it[1][1] = i;
      cathode.it[1][2] = ele.ip;
      break;
    }
  }

  // if cathode.it[1][2] is greater than ele.ip, set cathode.it[1][2] = ele.ip

  if ( cathode.it[1][2] > ele.ip) cathode.it[1][2] = ele.ip;

  delete_int_vector( m, 0);
  delete_int_vector( n, 0);
  delete_int_vector( m2, 0);
  delete_int_vector( n2, 0);
}


// **********************************************************************
// **********************************************************************


// read_one_table_data for reading the mesh data in one table

// aux[]    = array of data values in the table
// m[]      = array of principal mesh line numbers in z direction
// n[]      = array of principal mesh line numbers in r direction
// *ncolumn = number of columns in mesh data table
// *nrow    = number of rows    in mesh data talbe
// unit     = unit number


void read_one_table_data( double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit, int imax, int jmax)

{
  int    nvalues, j;
  double *value;

  value = new_double_vector( 0, jmax+1);

  // read mesh line numbers in z direction
  // (nvalues = number of columns of data)

  nvalues = read_line( unit, value);

  // check nvalues has a suitable value

  if ( nvalues < 2)
    error_message(" Too few principal mesh lines in z direction");

  if ( nvalues > jmax)
    error_message( "Too many principal mesh lines in z direction");

  // store number of columns and mesh line numbers in z-direction

  *ncolumn = nvalues;

  for (j = 1; j <= *ncolumn; ++j) m[j] = (int)value[j];

  // read  n[]   = principal mesh line numbers in the r direction
  //       *nrow = number of rows in mesh data table
  //       aux[] = coordinates at principal mesh points

  *nrow = 0;

  while( 1)
  {
    nvalues = read_line( unit, value);

    if ( nvalues == 0) break;

    if ( nvalues != *ncolumn+1)
       error_message( "Wrong number of coordinates in data table");

    if ( ++*nrow > imax)
      error_message( "Too many rows of coordinates in data table");

    n[*nrow] = (int)value[1];

    // coords converted to metres

    for (j = 1; j <= *ncolumn; ++j)
    if ( param.units == 'u')  aux[(j-1)*imax + *nrow] = 1.e-6 * value[j+1];
      else  aux[(j-1)*imax + *nrow] = 1.e-3 * value[j+1];
  }

  delete_double_vector( value, 0);  
}


// **********************************************************************
// **********************************************************************


// check_principal_mesh_numbers for checking if the principal numbers
// are exactly same in two tables


void check_principal_mesh_numbers( int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2)

{
  int i;

  if ( ncolumn2 != ncolumn)
  error_message( "different column numbers in two input data tables");

  if ( nrow2 != nrow)
  error_message( "different row numbers in two input data tables");

  for (i = 1; i <= ncolumn; ++i)
  if ( m2[i] != m[i])
  error_message( "different principal mesh numbers in two input data tables");

  for (i = 1; i <= nrow; ++i)
  if ( n2[i] != n[i])
  error_message( "different principal mesh numbers in two input data tables");
}


// **********************************************************************
// **********************************************************************


// set_source_z_and_r_coordinates for setting z and r coordinates
// in the principal mesh block

// m[]     = principal mesh line numbers in z direction
// n[]     = principal mesh line numbers in r direction


void set_source_z_and_r_coordinates( int m[], int n[],
     int i, int j, int nrow)

{
  int    ia, ib, ja, jb, iaxis, iaa, iba, iab, ibb;
  double fjba, rc1, rc2, ax, z10, z20;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;

  // set mesh point numbers (ia, ib, ja, jb) on four edges of the block

  ia   = 2*n[i-1] - 1;  // mesh point number i on upper edge
  ib   = 2*n[i]   - 1;  // mesh point number i on lower edge
  ja   = 2*m[j-1] - 1;  // mesh point number j on  left edge
  jb   = 2*m[j]   - 1;  // mesh point number j on right edge

  // if the the radii of curvature near the axis are both positive
  // and concentric, set the factor ax for exponential interpolation

  iaxis = (j-2)*arrd.imax + nrow;
  rc1   = mesh.rcz[iaxis-1];
  rc2   = mesh.rcz[arrd.imax+iaxis-1];
  fjba  = 1.0/(double)(jb-ja);
  ax    = 0.0;
  if ( rc1 > 0.0 && rc2 > 0.0)
  {
    z10 = set_curvature_centre( iaxis-1, rc1);
    z20 = set_curvature_centre( arrd.imax+iaxis-1, rc2);
    if ( fabs(z10-z20) < 0.001*rc2)  ax = pow( (rc2/rc1), fjba);
  }
  
  // set z and r coordinates at four vertices of the block

  iaa  = (j-2)*arrd.imax + i-1;  // index number for upper left vertex
  iba  = (j-2)*arrd.imax + i;    // index number for lower left vertex
  iab  = (j-1)*arrd.imax + i-1;  // index number for upper right vertex
  ibb  = (j-1)*arrd.imax + i;    // index number for lower right vertex

  zaa = mesh.z[iaa]; 
  zba = mesh.z[iba];
  zab = mesh.z[iab];
  zbb = mesh.z[ibb];

  raa = mesh.r[iaa];
  rba = mesh.r[iba];
  rab = mesh.r[iab];
  rbb = mesh.r[ibb];

  // set radii of curvature at four sides of the block

  rcl = mesh.rcz[iaa];  // radius of curvature on  left edge
  rcr = mesh.rcz[iab];  // radius of curvature on right edge

  rct = mesh.rcr[iaa];  // radius of curvature on upper edge
  rcb = mesh.rcr[iba];  // radius of curvature on lower edge

  // set z and r coordinates of mesh points in the block
  // using Coons patch

  set_mesh_point_coordinates( ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, arrd.imm);
}


// **********************************************************************
// **********************************************************************


double set_curvature_centre( int i, double rc)

{
  double z1, r1, z2, r2, z0, z21, r21, h, b, al, zx;

  z2  = mesh.z[i];
  r2  = mesh.r[i];
  z1  = mesh.z[i+1];
  r1  = mesh.r[i+1];
  z0  = 0.5*(z1+z2);
  z21 = z2 - z1;
  r21 = r2 - r1;
  h   = 0.5*sqrt( z21*z21+r21*r21);
  b   = ( fabs(rc) >= h) ? sqrt( rc*rc-h*h) : 0.0;
  al  = fabs(atan2( z21, r21));
  zx  = z0 - b*cos(al);

  return zx;
}


// **********************************************************************
// **********************************************************************


// set_mesh_point_coordinates for setting z and r coordinates
// inside the block using Coons patch

// a, b, c, d are lower-left, upper-left, lower-right and upper-right
// vertices respectively
// rcl, rcr, rct, rcb are radii of curvature for left, right, upper
// and lower boundaries respectively
// rc1, rc2 are radii of curvature for left and right boundaries near
// the axis
// ax is the exponential factor


void set_mesh_point_coordinates( double z[], double r[],
     double za, double ra, double zb, double rb, double zc, double rc,
     double zd, double rd, double rcl, double rcr, double rct,
     double rcb, double rc1, double rc2, double ax,
     int ja, int jb, int ia, int ib, int imm)

{
  int    i, j;
  double fjba, fiba, rc21, rx, u, v;
  double p1x,  p2x,  p3x,  p4x,  p1y,  p2y,  p3y,  p4y;
  double p1x0, p1x1, p3x0, p3x1, p1y0, p1y1, p3y0, p3y1;

  // set fjba and fiba

  fjba = (double)(jb - ja);
  fiba = (double)(ib - ia);

  // loops for each mesh point inside the block
  // calculate the z and r coordinates and store them

  // p1(t), p2(t), p3(t), p4(t) (t = 0 - 1) are Coons patch functions
  // p10, p11, p30, p31 are the Coons patch function values at four vertices

  straight_line_or_circle_arc( &p1x0, &p1y0, za, ra, zc, rc, rcb, 0.0, -1.0);
  straight_line_or_circle_arc( &p1x1, &p1y1, za, ra, zc, rc, rcb, 1.0, -1.0);
  straight_line_or_circle_arc( &p3x0, &p3y0, zb, rb, zd, rd, rct, 0.0, -1.0);
  straight_line_or_circle_arc( &p3x1, &p3y1, zb, rb, zd, rd, rct, 1.0, -1.0);

  rc21 = rc2 - rc1;
  for (j = ja; j <= jb; ++j)
  {
    if ( ax == 0.0)  u = (double)(j-ja)/fjba;
    else
    {
      rx = ( j-ja == 2*((j-ja)/2)) ? rc1*pow( ax, (double)(j-ja))
         : 0.5*rc1*(pow( ax, (double)(j-ja-1)) + pow( ax, (double)(j-ja+1)));
      u  = (rx-rc1)/rc21;
    }
    straight_line_or_circle_arc( &p1x, &p1y, za, ra, zc, rc, rcb, u, -1.0);
    straight_line_or_circle_arc( &p3x, &p3y, zb, rb, zd, rd, rct, u, -1.0);

    for ( i = ia; i <= ib; ++i)
    {
      v  = 1.0 - (double)(i-ia)/fiba;
      straight_line_or_circle_arc( &p2x, &p2y, za, ra, zb, rb, rcl, v, 1.0);
      straight_line_or_circle_arc( &p4x, &p4y, zc, rc, zd, rd, rcr, v, 1.0);
      z[(j-1)*imm+i] = (1.0-v)*p1x + (1.0-u)*p2x + v*p3x + u*p4x
                     - (1.0-u)*(1.0-v)*p1x0 - u*(1-v)*p1x1
                     - (1.0-u)*v*p3x0 - u*v*p3x1;
      r[(j-1)*imm+i] = (1.0-v)*p1y + (1.0-u)*p2y + v*p3y + u*p4y
                     - (1.0-u)*(1.0-v)*p1y0 - u*(1-v)*p1y1
                     - (1.0-u)*v*p3y0 - u*v*p3y1;
    }
  }
}


// **********************************************************************
// **********************************************************************


// straight_line_or_circle_arc for setting the x and y values
// for either a straight line or a circle arc


void straight_line_or_circle_arc( double *px, double *py,
     double x1, double y1, double x2, double y2, double rc,
     double t, double slt)

{
  double xm, ym, dx, dy, ds, s0, xc, yc, theta1, theta2, theta, signrc;

  // for the straight line (rc == 0)

  if ( rc == 0.0)
  {
    *px = x1 + (x2-x1)*t;
    *py = y1 + (y2-y1)*t;
  }

  // for the cirvle arc (rc != 0)

  else

  {
    signrc = ( rc > 0.0) ? 1.0 : -1.0;
    xm     = 0.5*(x1+x2);
    ym     = 0.5*(y1+y2);
    dx     = x2 - x1;
    dy     = y2 - y1;
    ds     = sqrt( dx*dx + dy*dy);
    s0     = rc*rc - 0.25*ds*ds;
    if ( s0 < 0.0)  error_message( "Radius of curvature too small");
    else  s0 = sqrt( s0);
    xc     = xm - signrc*slt*s0*dy/ds; // z position of curvatuve centre
    yc     = ym + signrc*slt*s0*dx/ds; // r position of curvatuve centre
    theta1 = arctan2( y1-yc, x1-xc);   // angle with z-axis at one end of arc
    theta2 = arctan2( y2-yc, x2-xc);   // angle with z-axis at another end of arc

    if ( fabs(theta2-theta1) > 1.01*constant.pi)
    {
      if ( theta1 < 0.0) theta1 += 2.*constant.pi;
      if ( theta2 < 0.0) theta2 += 2.*constant.pi;
    }
    else if ( fabs(theta2-theta1) >= 0.99*constant.pi)
    {
      if ( slt > 0.0)
      {
        if ( rc > 0.0 && theta1 > 0.0) theta1 -= 2.0*constant.pi;
        if ( rc < 0.0 && theta1 < 0.0) theta1 += 2.0*constant.pi;
      }
      if ( slt < 0.0)
      {
        if ( rc > 0.0 && theta1 < 0.0) theta1 += 2.0*constant.pi;
        if ( rc < 0.0 && theta1 > 0.0) theta1 -= 2.0*constant.pi;
      }
    }
    
    theta = theta1 + (theta2-theta1)*t;
    *px   = xc + fabs(rc)*cos(theta);
    *py   = yc + fabs(rc)*sin(theta);
  }
}


// **********************************************************************
// **********************************************************************


double arctan2( double y, double x)

{
  double t;

  if ( y == 0.0 && x == 0.0)  t = 0.0;
  else if ( y == 0.0)  t = ( x > 0.0) ? 0.0 : constant.pi;
       else  t = atan2( y, x);

  return t;
}


// **********************************************************************
// **********************************************************************


// compact_coordinate_values for compacting coordinate values in array z[]


void compact_coordinate_values( double z[], int ip, int jp, int imm)

{
  int i, j, k, l;

  // compact values from z[imm*jmm] into z[ip*jp]

  k = 0;
  for (j = 1; j <= jp; ++j)
  {
    l = (j-1) * imm;
    for (i = 1; i <= ip; ++i)  z[++k] = z[++l];
  }
}


// **********************************************************************
// **********************************************************************


// function to shift ele.r[] coordinates so they are all positive
// the required shift is stored in ele.rshift


void shift_r_coordinates()

{
  int    i, n;
  double rmin;

  // find minimum value of ele.r[]

  n = ele.ip * ele.jp;

  rmin = ele.r[1];

  for (i = 1; i <= n; ++i)
    if ( ele.r[i] < rmin)  rmin = ele.r[i];

  // set ele.rshift = shift required to make all values of ele.r[]
  //                  positive

  ele.rshift = ( rmin < 0.0) ?  -rmin :  0.0;

  // apply ele.rshift to all values of ele.r[]

  for (i = 1; i <= n; ++i)  ele.r[i] += ele.rshift;
}


// **********************************************************************
// **********************************************************************


void read_electrode_data()

{
  int    i, j, k, ia, ib, ja, jb, ia2, ib2, ja2, jb2, ipjp, iljl, nvalues;
  double value[50], ve, epsr0;

  // initialize ele.v to zero and eflag to '0', where v and eflag
  // means the potentials and flags on the internal mesh points
  // i.e. the number of total internal mesh points is (ele.ip-1)*(ele.jp-2)

  ipjp = ele.ip * ele.jp;
  for (i = 1; i <= ipjp; ++i)
  {
    ele.v[i]     = 0.0;
    ele.eflag[i] = '0';
  }

  // initialize ele.iflag to zero and ele.epsr to unity

  iljl = ele.il*ele.jl;
  for (i = 1; i <= iljl; ++i)
  {
    ele.iflag[i] = 0;
    ele.epsr[i]  = 1.0;
  }

  // initialize ele.jelax (position of the electrodes on axis) to zero

  ele.jelax = 0;

  // set iflag = 1 for elements adjacent to left-hand boundary

  for (i = 1; i <= ele.il; ++i) ele.iflag[i] = 1;

  // set iflag = 2 for elements adjacent to right-hand boundary

  for (i = iljl-ele.il+1; i <= iljl; ++i) ele.iflag[i] = 2;

  // set iflag = 3 for elements adjacent to outer boundary

  i = 1;  
  for (j = 1; j <= ele.jl; ++j)
  {
    ele.iflag[i] += 3;
    i += ele.il;
  }

  // read each line specifying the electrode data

  while ( 1)
  {
    nvalues = read_line( dat_file, value);
    if ( nvalues == 0) break;

    if ( nvalues != 5) error_message( "Wrong in electrode data");
    ja = (int)value[1];
    jb = (int)value[2];
    ia = (int)value[3];
    ib = (int)value[4];
    ve = value[5];

    // set jelax, if the electrode is on axis

    if ( ib == ele.il+1 && ja < jb && ja > ele.jelax)  ele.jelax = ja;

    // set appropriate values of v and eflag
    // ja2,jb2,ia2,ib2 are internal mesh point numbers specifying electrode

    ja2 = ( ja == 1)        ? 1          : ja + ja - 2;
    jb2 = ( jb == ele.jl+1) ? ele.jp - 2 : jb + jb -2;
    ia2 = ( ia == 1)        ? 1          : ia + ia - 2;
    ib2 = ib + ib - 2;

    for (j = ja2; j <= jb2; ++j)
    {
      k = (j-1)*(ele.ip-1);
      for (i = ia2; i <= ib2; ++i)
      {
        ele.v[k+i] = ve;
        ele.eflag[k+i] = '1';
      }
    }

    // set iflag for the elements inside and adjacent to the electrode

    set_flags_inside_or_adjacent_to_material
      ( ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 0);
  }

  // read each line specifying the dielectrics data

  while ( 1)
  {
    nvalues = read_line( dat_file, value);
    if ( nvalues == 0) break;

    if ( nvalues != 5) error_message( "Wrong in dielectrics data");
    ja    = (int)value[1];
    jb    = (int)value[2];
    ia    = (int)value[3];
    ib    = (int)value[4];
    epsr0 = value[5];

    // set appropriate values of epsr0
    // ja2,jb2,ia2,ib2 are internal mesh point numbers specifying dielectrics

    for (j = ja; j < jb; ++j)
    {
      k = (j-1)*ele.il;
      for (i = ia; i < ib; ++i)  ele.epsr[k+i] = epsr0;
    }
    
    // set iflag for the elements inside and adjacent to the dielectrics

    set_flags_inside_or_adjacent_to_material
      ( ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 1);
  }
}


// **********************************************************************
// **********************************************************************


void set_flags_inside_or_adjacent_to_material
     ( int ja, int jb, int ia, int ib, int il, int jl,
       int iflag[], int id)

{
  int k, k1, k2, ka, kb, kc, kd;

  // if ja == jb == 1 (i.e. cathode), return

  if ( ja == 1 && jb == 1)  return;

  // set iflag to 10 inside the material

  kc = (ja-1)*il + ib - 1;  // index number for lower  left corner
  kd = (jb-2)*il + ib - 1;  // index number for lower right corner
  ka = kc - (ib-ia) + 1;    // index number for upper  left corner
  kb = kd - (ib-ia) + 1;    // index number for upper right corner

  if ( kc < kd)
  for (k2 = kc; k2 <= kd; k2 += il)
  {
    k1 = k2 - (ib-ia) + 1;
    if ( k1 < k2)
    for (k = k1; k <= k2; ++k) iflag[k] = (id == 0) ? 10 : 11;
  }

  // for elements on the left of the material, set iflag to 2

  if ( ja > 2)  for (k = ka - il; k <= kc - il; ++k)
                 if ( iflag[k] < 10)  iflag[k] += 2;

  // for elements on the right of the material, set iflag to 1

  if ( jb < jl)  for (k = kb + il; k <= kd + il; ++k)
                  if ( iflag[k] < 10)  iflag[k] += 1;

  // for elements above the material, set iflag to 6

  if ( ia > 2)  for (k = ka-1; k <= kb-1; k += il)
                 if ( iflag[k] < 10)  iflag[k] += 6;

  // for elements below the material, set iflag to 3

  if ( ib < il)  for (k = kc+1; k <= kd+1; k += il) iflag[k] += 3;
}


// **********************************************************************
// **********************************************************************


// read_boundary_potentials for reading potentials around boundaries

// ele.vl[] = potentials on lefthand z boundary
// ele.vo[] = potentials on outer r boundary
// ele.vr[] = potentials on righthand z boundary

void read_boundary_potentials()

{
  int    i, j, k, kmax, j0, j1, k0, k1, ijl0, ijp0;
  double *z1, *r1, *s1;

  kmax = ( arrd.imm > arrd.jmm) ? arrd.imm : arrd.jmm;

  z1  = new_double_vector( 0, kmax+1);
  r1  = new_double_vector( 0, kmax+1);
  s1  = new_double_vector( 0, kmax+1);

  // copy z and r coordinates of left-hand z boundary into arrays z1 and r1
  // and set array s1 for the cumulative arc lengths along the boundary

  for (i = 1; i <= ele.ip; ++i)
  {
    z1[i] = ele.z[i];
    r1[i] = ele.r[i];
  }
  set_arc_lengths_along_boundary( s1, z1, r1, ele.ip);

  // read potentials on left-hand z boundary into array ele.vl

  read_potentials_along_boundary( ele.vl, s1, ele.il+1);

  // when the boundary is connected with an electrode,
  // check if the boundary potentials are set correctly 

  for (i = 1; i <= ele.il; ++i)
  if ( ele.iflag[i] == 10)
  {
    k0 = i + i - 1;
    k1 = k0 + 1;
    if ( ele.v[k0] != ele.vl[k0] || ele.v[k1] != ele.vl[k1])
    error_message
    ( "Left Boundary Potentials do not agree with Electrode Potentials");
  }

  ele.vcat = ele.vl[cathode.it[1][1]];  // set cathode potential vcat

  // copy z and r coordinates of outer r boundary into arrays z1 and r1
  // and set array s1 for the cumulative arc lengths along the boundary

  k = 1;
  for (j = 1; j <= ele.jp; ++j)
  {
    z1[j] = ele.z[k];
    r1[j] = ele.r[k];
    k += ele.ip;
  }
  set_arc_lengths_along_boundary( s1, z1, r1, ele.jp);

  // read potentials on outer r boundary into array ele.vo

  read_potentials_along_boundary( ele.vo, s1, ele.jl+1);

  // when the boundary is connected with an electrode,
  // check if the boundary potentials are set correctly 

  i = 1;
  for (j = 1; j <= ele.jl; ++j)
  {
    if ( ele.iflag[i] == 10)
    {
      j0 = j + j - 1;
      k0 = (2*j-2)*(ele.ip-1) + 1;
      if ( j < ele.jl)
      {
        j1 = j0 + 1;
        k1 = k0 + ele.ip - 1;
      }
      else
      {
        j1 = j0;
        k1 = k0;
      }
      if ( ele.v[k0]!=ele.vo[j0] || ele.v[k1]!=ele.vo[j1])
      error_message
      ( "Outer Boundary Potentials do not agree with Electrode Potentials");
    }
    i += ele.il;
  }

 // copy z and r coordinates of right-hand z boundary into arrays z1 and r1
 // and set array s1 for the cumulative arc lengths along the boundary

  k = (ele.jp - 1) * ele.ip +1;
  for (i = 1; i <= ele.ip; ++i)
  {
    z1[i] = ele.z[k];
    r1[i] = ele.r[k];
    ++k;
  }
  set_arc_lengths_along_boundary( s1, z1, r1, ele.ip);

  // read potentials on right-hand z boundary into array ele.vr

  read_potentials_along_boundary( ele.vr, s1, ele.il+1);

  // when the boundary is connected with an electrode,
  // check if the boundary potentials are set correctly 

  ijl0 = ele.il*ele.jl - ele.il;
  ijp0 = (ele.ip-1)*(ele.jp-2) - ele.ip + 1;
  for (i = 1; i <= ele.il; ++i)
  if ( ele.iflag[ijl0+i] == 10)
  {
    j0 = i + i - 1;
    j1 = j0 + 1;
    k0 = ijp0 + i + i - 1;
    k1 = k0 + 1;
    if ( ele.v[k0]!=ele.vr[j0] || ele.v[k1]!=ele.vr[j1])
    error_message
    ( "Right Boundary Potentials do not agree with Electrode Potentials");
  }

  delete_double_vector( z1, 0);  
  delete_double_vector( r1, 0);  
  delete_double_vector( s1, 0);  
}


// **********************************************************************
// **********************************************************************


// set_arc_lengths_along_boundary for setting the cumulative arc lengths
// along a set of stright line segments


void set_arc_lengths_along_boundary( double s1[], double z1[], double r1[],
     int ip)

{
  int    i;
  double dz, dr;

  s1[1] = 0.0;
  for (i = 2; i <= ip; ++i)
  {
    dz    = z1[i] - z1[i-1];
    dr    = r1[i] - r1[i-1];
    s1[i] = s1[i-1] + sqrt( dz*dz + dr*dr);
  }
}


// **********************************************************************
// **********************************************************************


// read_potentials_along_boundary for reading potentials along one boundary

// ele.vl[] = potentials on boundary
// s1[]     = arc lengths on boundary
// iboun    = end of mesh point number

void read_potentials_along_boundary( double vl[], double s1[], int iboun)

{
  int    nvalues, ia, ib, ia2, ib2, i, i2;
  double value[50], va, vb, x;

  // read ib = mesh line number of the first mesh line on the boundary
  //      vb = the cooresponding potential

  nvalues = read_line( dat_file, value);
  if ( nvalues != 2) error_message( "Wrong data in boundary potentials");

  ib = (int)value[1];
  vb = value[2];

  // if ib != 1, write error message

  if ( ib != 1) error_message( "Wrong data in boundary potentials");

  // read the boundary potentials on next line of data
  // if ib > iboun, write error message

  do
  {
    // set ia = ib and va = vb

    ia = ib;
    va = vb;

    // read ib and vb

    nvalues = read_line( dat_file, value);
    if ( nvalues != 2) error_message( "Wrong data in boundary potentials");

    ib = (int)value[1];
    if ( ib > iboun) error_message( "Wrong data in boundary potentials");

    vb = value[2];

    // set potential values by a linear interpolation between va and vb
    // for the mesh points between ia and ib

    ia2 = ia + ia -1;
    ib2 = ib + ib -1;
    x = (vb-va)/(s1[ib2]-s1[ia2]);
    for (i = ia; i <= ib; ++i)
    {
      i2 = i + i -1;
      vl[i2] = va + (s1[i2]-s1[ia2])*x;
      if (i < ib) vl[i2+1] = va + (s1[i2+1]-s1[ia2])*x;
    }

  } while ( ib != iboun);
}


// **********************************************************************
// **********************************************************************


void read_magnetic_lens_data()

{
  if ( param.m == 1)
  {
    open_mag_lens_files();

    set_mag_lens_array_dimensions();

    allocate_mag_lens_memory();

    read_magnetic_lens_title();

    if ( mag.iaxb)  read_axial_magnetic_fields();
    else
    {
      read_magnetic_lens_mesh_data();

      read_polepiece_data();

      read_magnetic_potentials();
    }
  }
  else mag.imag = 0;
}


// **********************************************************************
// **********************************************************************


void open_mag_lens_files()

{
  if ( title.rootm[0] == '\0')
  {
    printf( "\nEnter Magnetic Lens Root Filename:     ");
    gets( title.rootm);
  }

  printf( "\nOpening files:\n\n");

  if ( mag.iaxb) 
    mlaxb_file = open_one_file( title.rootm, "axb", "r");
  else
  {
    mldat_file = open_one_file( title.rootm, "dat", "r");
    mlpot_file = open_one_file( title.rootm, "pot", "r");
  }
}


// **********************************************************************
// **********************************************************************


// set_mag_lens_array_dimensions for setting the array dimensions
// from input data file mldat_file


void set_mag_lens_array_dimensions()

{
  int    nvalues, i;
  char   line[133], term[11];
  double value[250];

  // read arrd.jmaxb for axial magnetic flux density distribution

  if ( mag.iaxb)
  {
    // skip over 7 lines

    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);

    arrd.jmaxb = 0;
    do
    {
      nvalues = read_line( mlaxb_file, value);
      if ( nvalues == 2) ++arrd.jmaxb;
      else               break;
    }
    while ( 1);
    rewind( mlaxb_file);
  }

  // read arrd.jm for axial magnetic flux density distribution

  else
  {
    // read magnetic scalar or vector potential from mlpot_file and set ksv

    read_line( mlpot_file, value);
    read_line( mlpot_file, value);
    fgets( line, 132, mlpot_file);
    for (i = 0; i <= 9; ++i)
    term[i] = (char)tolower( (int)line[i+9]);
    term[10] = '\0';

    mag.ksv = 0;
    if ( strcmp( term, "potentials") == 0)  mag.ksv = 1; // for scalar potential
    if ( strcmp( term, "magnetic f") == 0)  mag.ksv = 2; // for vector potential

    if ( mag.ksv == 0)
    error_message( "Wrong version of magnetic lens program has been used");
      
    rewind( mlpot_file);

    // skip over three lines on mldat_file

    read_line( mldat_file, value);            // skip one line
    nvalues  = read_line( mldat_file, value); // read mag.nsym
    mag.nsym = ( nvalues >= 2) ? (int)value[2] : 0;
    read_line( mldat_file, value);            // skip one line

    // read maximum mesh line number jmaxl in z direction

    nvalues     = read_line( mldat_file, value);
    arrd.jmaxl0 = (int)value[nvalues];
    arrd.jmaxl  = ( mag.nsym == 0) ? arrd.jmaxl0 : 2*arrd.jmaxl0 - 1;

    // read maximum mesh line number imaxl in r direction

    while ( 1)
    {
      nvalues = read_line( mldat_file, value);
      if ( nvalues == 0) break;
      arrd.imaxl = (int)value[1];
    }

    rewind( mldat_file);

    // set some relevant array dimensions

    arrd.imml  = 2*arrd.imaxl - 1; // maximum mesh point number in r direction
    arrd.jmml  = 2*arrd.jmaxl - 1; // maximun mesh point number in z direction

    arrd.ijml  = arrd.imaxl*arrd.jmaxl; // maximum total mesh line number
    arrd.ijmml = arrd.imml*arrd.jmml;   // maximum total mesh point number
  }
}


// **********************************************************************
// **********************************************************************


// allocate_mag_lens_memory for allocating memory dynamically for ml arrays


void allocate_mag_lens_memory()

{
  if ( mag.iaxb)
  {
    // arrays related to the axial magnetic fields

    mag.z0  = new_double_vector( 0, arrd.jmaxb+1);
    mag.b0  = new_double_vector( 0, arrd.jmaxb+1);

    mag.zax = new_double_vector( 0, arrd.jmm+1);
    mag.b   = new_double_vector( 0, arrd.jmm+1);
    mag.b1  = new_double_vector( 0, arrd.jmm+1);
    mag.b2  = new_double_vector( 0, arrd.jmm+1);
    mag.b3  = new_double_vector( 0, arrd.jmm+1);
  }

  else

  {
    // arrays related to the mesh of magnetic lens

    meshl.z   = new_double_vector( 0, arrd.ijml+1);
    meshl.r   = new_double_vector( 0, arrd.ijml+1);
    meshl.rcz = new_double_vector( 0, arrd.ijml+1);
    meshl.rcr = new_double_vector( 0, arrd.ijml+1);

    mag.z     = new_double_vector( 0, arrd.ijmml+1);
    mag.r     = new_double_vector( 0, arrd.ijmml+1);

    // arrays related to the potential values of magnetic lens

    mag.v     = new_double_vector( 0, arrd.ijmml+1);

    // arrays related to the mapping coefficients of magnetic lens

    mag.amap = new_double_vector( 0, arrd.ijml*NPTS+1);
    mag.bmap = new_double_vector( 0, arrd.ijml*NPTS+1);
    mag.duv  = new_double_vector( 0, arrd.ijml*NPDS+1);

    // arrays related to the flags of magnetic lens

    mag.iflag = new_int_vector( 0, arrd.ijml+1);
    mag.fflag = new_char_vector( 0, arrd.ijml+1);

    // arrays related to the magnetic lens mesh numbers of initial rays

    mag.iqi   = new_int_vector( 0, arrd.lmax+1);
    mag.jqi   = new_int_vector( 0, arrd.lmax+1);
  }
}


// **********************************************************************
// **********************************************************************


void read_magnetic_lens_title()

{
  double value[50];

  // set title.titlee as a blank line

  title.titlem[0] = ' ';
  title.titlem[1] = '\n';

  // find a line starting with "title"

  if ( mag.iaxb)
  {
    fgets( title.titlem, 132, mlaxb_file);

    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
    read_line( mlaxb_file, value);
  }
  else
  {
    fgets( title.titlem, 132, mldat_file);

    read_line( mldat_file, value);
    read_line( mldat_file, value);
  }
}


// **********************************************************************
// **********************************************************************


void read_axial_magnetic_fields()

{
  int    i, j, ipjp;
  double value[50];
  double zmin, zmax, dz;
  double *b01, *b02, *b03;

  mag.jmaxb = arrd.jmaxb;

  // allocate b01, b02 and b03

  b01 = new_double_vector( 0, mag.jmaxb+1);
  b02 = new_double_vector( 0, mag.jmaxb+1);
  b03 = new_double_vector( 0, mag.jmaxb+1);

  // set zmin and zmax for the minimum and maximum of gun region

  zmin = zmax = ele.z[1];
  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  {
    if ( zmin > ele.z[i]) zmin = ele.z[i];
    if ( zmax < ele.z[i]) zmax = ele.z[i];
  }

  // set mag.zax as the axial positions of mesh points

  dz = (zmax-zmin)/(double)ele.jp;
  mag.zax[1] = zmin;
  for (j = 2; j < ele.jp; ++j)  mag.zax[j] = mag.zax[j-1] + dz;
  mag.zax[ele.jp] = zmax;

  // read mag.b0 form mlaxb_file

  for (i = 1; i <= mag.jmaxb; ++i)
  {
    read_line( mlaxb_file, value);
    mag.z0[i] = ( param.units == 'u')
              ? 1.e-6*value[1]+mag.zml
              : 1.e-3*value[1]+mag.zml;
    mag.b0[i] = value[2];
  }

  rewind( mlaxb_file);

  // interpolate and differentiate flux density distribution
  // using cubic spline technique

  calculate_derivatives( mag.z0, mag.b0, mag.jmaxb, b01);
  calculate_derivatives( mag.z0, b01, mag.jmaxb, b02);
  calculate_derivatives( mag.z0, b02, mag.jmaxb, b03);

  interpolate_flux_densities( mag.z0, mag.b0, mag.jmaxb, mag.zax, mag.b, arrd.jmm);
  interpolate_flux_densities( mag.z0, b01, mag.jmaxb, mag.zax, mag.b1, arrd.jmm);
  interpolate_flux_densities( mag.z0, b02, mag.jmaxb, mag.zax, mag.b2, arrd.jmm);
  interpolate_flux_densities( mag.z0, b03, mag.jmaxb, mag.zax, mag.b3, arrd.jmm);

  delete_double_vector( b01, 0);
  delete_double_vector( b02, 0);
  delete_double_vector( b03, 0);
}


// **********************************************************************
// **********************************************************************


// calculate_derivatives for calculating the derivatives using
// cubic spline technique


void calculate_derivatives( double z[], double b[], int n, double b1[])

{
  int    i;
  double *s, *a, *d;

  s = new_double_vector( 0, n+1);
  a = new_double_vector( 0, n+1);
  d = new_double_vector( 0, n+1);

  // caluclate the cubic spline coefficients s and d

  calculate_cubic_spline_coefficients( z, b, n, s, a, d);

  // calculate the first derivative b1

  for (i = 1; i < n; ++i)
  b1[i] = (b[i+1]-b[i])/d[i] - (s[i]+s[i]+s[i+1])*d[i]/6.0;
  b1[n] = (b[n]-b[n-1])/d[n-1] + s[n-1]*d[n-1]/6.0;

  delete_double_vector( s, 0);
  delete_double_vector( a, 0);
  delete_double_vector( d, 0);
}


// **********************************************************************
// **********************************************************************


// calculate_cubic_spline_coefficients for calculating cubic spline
// coefficients s


void calculate_cubic_spline_coefficients( double x[], double y[], int n,
     double s[], double a[], double d[])

{
  int    i, j;
  double p;

  // set coefficients d = intervals in x

  for (i = 1; i < n; ++i) d[i] = x[i+1] - x[i];

  // set coefficients a and b of symmetric matrix equation
  // coefficients b are stored in s

  for (i = 2; i < n; ++i)
  {
    s[i] = 6.0*((y[i+1]-y[i])/d[i] - (y[i]-y[i-1])/d[i-1]);
    a[i] = 2.0*(d[i-1]+d[i]);
  }

  // solve symmetric matrix equation a * s = b (solution s overwrites b)

  // step 1 - gaussian elimination

  for (i = 3; i < n; ++i)
  {
    p     = d[i-1] / a[i-1];
    s[i] -= p*s[i-1];
    a[i] -= p*d[i-1];
  }

  // step 2 - backward substitution

  s[n-1] = s[n-1] / a[n-1];
  for (j = 2; j < n-1; ++j)
  {
    i = n - j;
    s[i] = (s[i]-d[i]*s[i+1])/a[i];
  }

  // insert zero end curvature conditions s[1] = s[n] = 0

  s[1] = 0.0;
  s[n] = 0.0;
}


// **********************************************************************
// **********************************************************************


// interpolate_flux_densities for interpolating flux density distribution
// at some z coordinates for source using a cubic spline curve


void interpolate_flux_densities( double z0[], double b0[], int n0,
     double z[], double b[], int n)

{
  int    i, j, k, jp;
  double *s, *t, *u;
  double h, as, bs, cs, ds, d1, d2;

  s = new_double_vector( 0, n0+1);
  t = new_double_vector( 0, n0+1);
  u = new_double_vector( 0, n0+1);

  // caluclate the cubic spline coefficients s and u

  calculate_cubic_spline_coefficients( z0, b0, n0, s, t, u);

  // initialize i and j
  // i is used in accessing elements of z and b
  // j is used in accessing elements of z0, b0, s

  i = 1;
  j = 0;

  // calculate interpolation coefficients

  label1:
  ++j;

  jp = j + 1;
  if ( jp > n0) goto label4;

  h  = z0[jp] - z0[j];
  as = s[j]/(6.0*h);
  bs = s[jp]/(6.0*h);
  cs = b0[j]/h - s[j]*h/6.0;
  ds = b0[jp]/h - s[jp]*h/6.0;

  // if z[i] <= z0[1],  set b[i] = b0[1]
  // if z[i] >= z0[n0], set b[i] = b0[n0]

  label2:
  if ( z[i] <= z0[1])
  {
    b[i] = b0[1];
    goto label3;
  }

  if ( z[i] >= z0[n0])
  {
    b[i] = b0[n0];
    goto label3;
  }

  // if z[i] is greater than z0[j+1], increase j by 1 and recalculate
  // interpolation coefficients

  if ( z[i] > z0[jp])  goto label1;
  else
  {
    d1 = z0[jp] - z[i];
    d2 = z[i]   - z0[j];
    b[i] = as*d1*d1*d1 + bs*d2*d2*d2 + cs*d1 + ds*d2;
  }

  // increment i by 1

  label3:
  ++i;
  if (i <= n && jp <= n0)  goto label2;

  label4:
  if ( jp > n0 && i < n)
    for (k = 1; k <= n; ++k)  b[k] = b0[n0];

  delete_double_vector( s, 0);
  delete_double_vector( t, 0);
  delete_double_vector( u, 0);
}


// **********************************************************************
// **********************************************************************


// read_magnetic_lens_mesh_data for reading the magnetic lens mesh data
// from mldat_file

//  ncolumn = number of columns in mesh data table
//  nrow    = number of rows    in mesh data talbe
//  z[]     = z coordinates at each mesh point
//  r[]     = r coordinates at each mesh point
//  il      = number of mesh lines in r direction
//  jl      = number of mesh lines in z direction
//  ip      = number of mesh points in r direction
//  jp      = number of mesh points in z direction
//  m[]     = principal mesh line numbers in z direction
//  n[]     = principal mesh line numbers in r direction


void read_magnetic_lens_mesh_data()

{
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, l, ipjp0, ipjp;
  int    *m, *n, *m2, *n2;
  double zsym;

  // allocate arrays m, n, m2, n2

  m  = new_int_vector( 0, arrd.jmaxl0+1);
  n  = new_int_vector( 0, arrd.imaxl+1);
  m2 = new_int_vector( 0, arrd.jmaxl0+1);
  n2 = new_int_vector( 0, arrd.imaxl+1);

  // read meshl.z[] = z-coordinates at principal mesh points

  read_one_table_data( meshl.z,  m,  n,  &ncolumn,  &nrow, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  // read meshl.r[] = r-coordinates at principal mesh points

  read_one_table_data( meshl.r, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // read meshl.rcz[] = radii of curv. in z at principal mesh points

  read_one_table_data( meshl.rcz, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // read meshl.rcr[] = radii of curv. in r at principal mesh points

  read_one_table_data( meshl.rcr, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers( m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  // set number of finite elements in z and r directions

  mag.il  = n[nrow]    - 1;
  mag.jl0 = m[ncolumn] - 1;

  mag.jl  = (mag.nsym == 0) ? mag.jl0 : 2*mag.jl0;

  if ( mag.il > arrd.imaxl) error_message( "Too many mesh lines in r direction");
  if ( mag.jl > arrd.jmaxl) error_message( "Too many mesh lines in z direction");

  // set number of mesh points in z and r directions

  mag.ip  = 2*mag.il  + 1;
  mag.jp0 = 2*mag.jl0 + 1;
  mag.jp  = 2*mag.jl  + 1;

  // set z and r coordinates for each principal block of the mesh

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
    set_mag_lens_z_and_r_coordinates( m, n, i, j);

  // compact coordinate values in z[] and r[]

  compact_coordinate_values( mag.z, mag.ip, mag.jp0, arrd.imml);
  compact_coordinate_values( mag.r, mag.ip, mag.jp0, arrd.imml);

  // if mag.nsym = 1, set the positive half of z and r coordinates

  if ( mag.nsym == 1)
  {
    ipjp0 = mag.ip*mag.jp0;

    zsym = mag.z[ipjp0];
    for (j = mag.jp0+1; j <= mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      l = (2*mag.jp0-j-1)*mag.ip + i;
      mag.z[k] = 2.0*zsym - mag.z[l];
      mag.r[k] = mag.r[l];
    }
  }

  // set r coordinates at the axis exactly to zero

  ipjp  = mag.ip*mag.jp;
  for (i = mag.ip; i <= ipjp; i += mag.ip)  mag.r[i] = 0.0;

  // add the shift of magnetic lens mag.zml into z coordinates

  for (i = 1; i <= ipjp; ++i) mag.z[i] += mag.zml;

  delete_int_vector( m, 0);
  delete_int_vector( n, 0);
  delete_int_vector( m2, 0);
  delete_int_vector( n2, 0);
}


// **********************************************************************
// **********************************************************************


// set_mag_lens_z_and_r_coordinates for setting z and r coordinates
// in the principal mesh block

// m[]     = principal mesh line numbers in z direction
// n[]     = principal mesh line numbers in r direction


void set_mag_lens_z_and_r_coordinates( int m[], int n[], int i, int j)

{
  int    ia, ib, ja, jb, iaa, iba, iab, ibb;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;

  // set mesh point numbers (ia, ib, ja, jb) on four edges of the block

  ia   = 2*n[i-1] - 1;  // mesh point number i on upper edge
  ib   = 2*n[i]   - 1;  // mesh point number i on lower edge
  ja   = 2*m[j-1] - 1;  // mesh point number j on  left edge
  jb   = 2*m[j]   - 1;  // mesh point number j on right edge

  // set z and r coordinates at four vertices of the block

  iaa  = (j-2)*arrd.imaxl + i-1;  // index number for upper left vertex
  iba  = (j-2)*arrd.imaxl + i;    // index number for lower left vertex
  iab  = (j-1)*arrd.imaxl + i-1;  // index number for upper right vertex
  ibb  = (j-1)*arrd.imaxl + i;    // index number for lower right vertex

  zaa = meshl.z[iaa]; 
  zba = meshl.z[iba];
  zab = meshl.z[iab];
  zbb = meshl.z[ibb];

  raa = meshl.r[iaa];
  rba = meshl.r[iba];
  rab = meshl.r[iab];
  rbb = meshl.r[ibb];

  // set radii of curvature at four sides of the block

  rcl = meshl.rcz[iaa];  // radius of curvature on  left edge
  rcr = meshl.rcz[iab];  // radius of curvature on right edge

  rct = meshl.rcr[iaa];  // radius of curvature on upper edge
  rcb = meshl.rcr[iba];  // radius of curvature on lower edge

  //  set z and r coordinates of mesh points in the block
  //  using linear Coons patch

  set_mesh_point_coordinates( mag.z, mag.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, 0.0, 0.0, 0.0, ja, jb, ia, ib, arrd.imml);
}


// **********************************************************************
// **********************************************************************


void read_polepiece_data()

{
  int    i, j, ia, ib, ja, jb, jax, jbx, iljl, nvalues;
  double value[50];

  // initialize mag.iflag to zero

  iljl = mag.il * mag.jl;
  for (i = 1; i <= iljl; ++i) mag.iflag[i] = 0;

  // set iflag = 1 for elements adjacent to left-hand boundary

  for (i = 1; i <= mag.il; ++i) mag.iflag[i] = 1;

  // set iflag = 2 for elements adjacent to right-hand boundary

  for (i = iljl-mag.il+1; i <= iljl; ++i) mag.iflag[i] = 2;

  // set iflag = 3 for elements adjacent to outer boundary

  i = 1;  
  for (j = 1; j <= mag.jl; ++j)
  {
    mag.iflag[i] += 3;
    i += mag.il;
  }

  // read each line specifying the polepiece data/

  while ( 1)
  {
    nvalues = read_line( mldat_file, value);
    if ( nvalues == 0) break;

    if ( nvalues != 5) error_message( "Wrong in polepiece data");
    ja   = (int)value[1];
    jb   = (int)value[2];
    ia   = (int)value[3];
    ib   = (int)value[4];

    // set iflag for the elements inside and adjacent to the polepiece

    set_flags_inside_or_adjacent_to_material
      ( ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0);

    // if mag.nsym = 1, set iflag for the elements on the positive half plane

    if ( mag.nsym == 1)
    {
      jax = 2*(mag.jl0+1) - jb;
      jbx = 2*(mag.jl0+1) - ja;
      
      set_flags_inside_or_adjacent_to_material
        ( jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0);
    }
  }

  // for vector potentials, specify coil windings

  if ( mag.ksv == 2)
  {
    do
    {
      nvalues = read_line( mldat_file, value);
      if ( nvalues > 4)
      {
        ja = (int)value[1];
        jb = (int)value[2];
        ia = (int)value[3];
        ib = (int)value[4];
        set_flags_inside_or_adjacent_to_material
          ( ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0);

        if ( mag.nsym == 1)
        {
          jax = 2*(mag.jl0+1) - jb;
          jbx = 2*(mag.jl0+1) - ja;

          set_flags_inside_or_adjacent_to_material
            ( jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0);
        }
      }
      else if ( nvalues == 0) break;
      else error_message( "Wrong data specifying coil windings");
    } while ( 1);
  }

  // read excitation from mlpot_file

  read_line( mlpot_file, value);
  read_line( mlpot_file, value);
  read_line( mlpot_file, value);

  nvalues = read_line( mlpot_file, value);
  if ( nvalues > 0) mag.ani = value[1];
  else
  error_message( "Wrong version of magnetic lens program has been used");

  rewind( mlpot_file);
}


// **********************************************************************
// **********************************************************************


void read_magnetic_potentials()

{
  int    i, j, k, l, j5, ja, jb, jc, ipjp, ipjp0;
  double value[50], factor, vc, pi2;

  // skip over four lines on mlpot_file

  read_line( mlpot_file, value);
  read_line( mlpot_file, value);
  read_line( mlpot_file, value);
  read_line( mlpot_file, value);

  // set j5 = first integer equal to or greater than mag.jp
  //          which is an exact multiple of 5

  j5 = ((mag.jp0+4)/5)*5;

  // loop for reading values of mag.v in groups of 5

  for (jc = 5; jc <= j5; jc += 5)
  {
    // set range of values of j which are to be read

    ja = jc - 4;
    jb = jc;
    if ( jb > mag.jp0) jb = mag.jp0;

    read_line( mlpot_file, value);

    // read scalar potential values mag.v for each value of i

    for (i = 1; i <= mag.ip; ++i)
    {
      read_line( mlpot_file, value);
      k = 1;
      for (j = ja; j <= jb; ++j) mag.v[(j-1)*mag.ip+i] = value[++k];
    }
    read_line( mlpot_file, value);
  }    
  read_line( mlpot_file, value);

  // if mag.nsym = 1, set magnetic potentials at positive half plane

  ipjp  = mag.ip*mag.jp;

  if ( mag.nsym == 1)
  {
    if ( mag.ksv == 1)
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

  // for vector potential (ksv == 2), set v = r*a

  if ( mag.ksv == 2)
  {
    pi2 = 8.0*atan(1.0);
    for (i = 1; i <= ipjp; ++i)  mag.v[i] /= pi2;
  }

  // find factor for potentials

  factor = mag.at/mag.ani;

  // multiply the potentials by the exciation factor

  for (i = 1; i <= ipjp; ++i)  mag.v[i] *= factor;
}


// **********************************************************************
// **********************************************************************
  

void initialize_some_variables()

{
  int    i, j, ikt, ijpt, iljl;
  double zsmax, zmmax;

  param.iter     = 0;   // initialize starting number of iteration to zero
  cathode.curold = 0.0; // initialize source current to zero

  // initialize initial current densities cj0 to zero

  ikt = arrd.imm*cathode.kt;
  for (i = 1; i <= ikt; ++i)  cathode.cj0[i] = 0.0;

  cathode.c        = 0.5;  // initialize under relaxation coefficient = 0.5
  cathode.err_cur  = 1.0;  // initialize error of current = 1.0
  cathode.err_cur0 = 1.0;  // initialize error of current = 1.0

  // initialize space charge terms to zero

  ijpt = arrd.ijm*NPTS;
  for (i = 1; i <= ijpt; ++i)  ele.q[i] = 0.0;

  // initialize beam envelope to zero

  for (j = 1; j <= arrd.jmax; ++j) ray.renold[j] = 0.0;

  // initialize magnetic flags to '0'

  if ( param.m == 1 && mag.iaxb == 0)
  {
    iljl = mag.il*mag.jl;
    for (i = 1; i <= iljl; ++i) mag.fflag[i] = '0';
  }

  // set ray.zexit = position of the exit plane

  if ( ele.jelax > 0 && cathode.it[1][2] == ele.ip)
    ray.zexit = ele.z[(2*ele.jelax-1)*ele.ip];
  else
  {
    zsmax = ele.z[ele.ip*ele.jp];
    zmmax = ( param.m == 1 && mag.iaxb == 0) ? mag.z[mag.ip*mag.jp] : -1.e7;
    if ( zsmax > zmmax)  ray.zexit = zsmax;
    else                 ray.zexit = zmmax;
  }

  if ( ray.zexit > ray.zexread)  ray.zexit = ray.zexread;

  // set ray.zleft = position of the left boundary of source

  ray.zleft = 1.e6;
  for (i = 1; i <= ele.ip; ++i)
  if ( ray.zleft > ele.z[i]) ray.zleft = ele.z[i];

  ray.t0     = 0.0;
  ray.lexit  = 0;
  ray.recl   = 2*sizeof(double);
  ray.itstep = 0;
}


// **********************************************************************
// **********************************************************************


void set_source_and_ml_mapping_coefficients()

{
  // set mapping coefficients array for electron source

  set_mapping_coefficients_array
    ( ele.z, ele.r, ele.amap, ele.bmap, ele.il, ele.jl);

  // if param.m = 1, set mapping coefficients array for mag lens

  if ( param.m == 1 && mag.iaxb == 0) set_mapping_coefficients_array
    ( mag.z, mag.r, mag.amap, mag.bmap, mag.il, mag.jl);
}


// **********************************************************************
// **********************************************************************


void set_mapping_coefficients_array( double z[], double r[],
     double amap[], double bmap[], int il, int jl)

{
  int    il1, ip, i, j, k = 0, l, i2, j2, kp = 0, kq = 0;
  double z1, z2, z3, z4, z5, z6, z7, z8, z9;
  double r1, r2, r3, r4, r5, r6, r7, r8, r9;

  // loops for each element
  // the number of elements in vertical direction is set to il + 1
  // which is one more than the actual number of elements

  il1 = il + 1;
  ip  = il + il +1;
  l   = 0;
  for (j = 1; j <= jl; ++j)
  {
    j2 = j + j - 2;

    for (i = 1; i <= il1; ++i)
    {  
      // set z and r coordinates at 9 points of an element

      if ( i < il1) 
      {
        i2 = i + i -1;
        k  = j2*ip + i2;
        kp = k  + ip;
        kq = kp + ip;

        z1 = z[k];
        z2 = z[k+1];
        z3 = z[k+2];
        z4 = z[kp];
        z5 = z[kp+1];
        z6 = z[kp+2];
        z7 = z[kq];
        z8 = z[kq+1];
        z9 = z[kq+2];

        r1 = r[k];
        r2 = r[k+1];
        r3 = r[k+2];
        r4 = r[kp];
        r5 = r[kp+1];
        r6 = r[kp+2];
        r7 = r[kq];
        r8 = r[kq+1];
        r9 = r[kq+2];
      }
      else
      {
        z1 = z3;
        z3 = z[k];
        z4 = z6;
        z6 = z[kp];
        z7 = z9;
        z9 = z[kq];

        r1 = 0.0;
        r2 = -r2;
        r3 = -r[k];
        r4 = 0.0;
        r5 = -r5;
        r6 = -r[kp];
        r7 = 0.0;
        r8 = -r8;
        r9 = -r[kq];
      }

      // set mapping coefficients amap and bmap

      amap[l+1] = z5;
      amap[l+2] = 0.5 *(-z2+z8);
      amap[l+3] = 0.5 *( z4-z6);
      amap[l+4] = 0.25*(-z1+z3+z7-z9);
      amap[l+5] = 0.5 *( z8-z5-z5+z2);
      amap[l+6] = 0.5 *( z4-z5-z5+z6);
      amap[l+7] = 0.25*( z1-z3-z4-z4+z6+z6+z7-z9);
      amap[l+8] = 0.25*(-z1+z2+z2-z3+z7-z8-z8+z9);
      amap[l+9] = 0.25*( z1-z2-z2+z3-z4-z4+4.0*z5-z6-z6+z7-z8-z8+z9);

      bmap[l+1] = r5;
      bmap[l+2] = 0.5 *(-r2+r8);
      bmap[l+3] = 0.5 *( r4-r6);
      bmap[l+4] = 0.25*(-r1+r3+r7-r9);
      bmap[l+5] = 0.5 *( r8-r5-r5+r2);
      bmap[l+6] = 0.5 *( r4-r5-r5+r6);
      bmap[l+7] = 0.25*( r1-r3-r4-r4+r6+r6+r7-r9);
      bmap[l+8] = 0.25*(-r1+r2+r2-r3+r7-r8-r8+r9);
      bmap[l+9] = 0.25*( r1-r2-r2+r3-r4-r4+4.0*r5-r6-r6+r7-r8-r8+r9);
      l += NPTS;
    }
  }
}


// **********************************************************************
// **********************************************************************


// read_initial_ray_conditions for reading initial ray conditions
// when this is a lens system and the space charge effect is considered


void read_initial_ray_conditions()

{
  int    nvalues;
  double value[50], zi, xi, yi, xdi, ydi, vi, ei, eth, vdot, sina, cosa,
         sinp, cosp;
  char   line[251];

  if ( param.el && param.lp == 'p')
  {
    ray.ci[0] = 0.0;

    // read some parameters from gfcs_file

    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    fgets( line, 250, gfcs_file);
    sscanf( line+33,"%lg", &zi);
    read_line( gfcs_file, value);
    fgets( line, 250, gfcs_file);
    sscanf( line+33,"%lg", &vi);
    read_line( gfcs_file, value);
    fgets( line, 250, gfcs_file);
    sscanf( line+33,"%lg", &param.dv);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);
    read_line( gfcs_file, value);

    // read initial value of typical thermal ray from gfcs_file

    fgets( line, 250, gfcs_file);
    sscanf( line+13, "%lg%lg%lg%lg", &xi, &yi, &xdi, &ydi);
    read_line( gfcs_file, value);

    eth = vi*(1.0+param.eps0*vi) + param.dv*(1.0+2.*param.eps0*vi);

    // set zt0, xt0, yt0 = coordinates of initial thermal ray

    ray.zq = ray.zent;
    if ( param.units == 'm')
    {
      ray.xq = 1.e-3*xi;
      ray.yq = 1.e-3*yi;
    }
    else
    {
      ray.xq = 1.e-6*xi;
      ray.yq = 1.e-6*yi;
    }
    ray.alpha = atan(xdi);
    ray.phi   = atan(ydi);

    compute_initial_ray_coordinates();

    vdot     = sqrt( 2.*param.eta*eth);
    sina     = sin(ray.alpha);
    cosa     = sqrt( 1.0-sina*sina);
    sinp     = sin(ray.phi);
    cosp     = sqrt( 1.0-sinp*sinp);

    ray.xt0  = ray.xq;
    ray.yt0  = ray.yq;
    ray.zt0  = ray.zq;
    ray.xdt0 = vdot*sina*cosp;
    ray.ydt0 = vdot*sina*sinp;
    ray.zdt0 = vdot*cosa;

    ele.iqt  = ele.iq;
    ele.jqt  = ele.jq;

    if ( param.m)
    {
      mag.iqt = mag.iq;
      mag.jqt = mag.jq;
    }

    // read the initial ray conditions from gfcs_file

    ray.lti = 0;
    do
    {
      nvalues = read_line( gfcs_file,value);
      if ( nvalues != 5) break;
      else
      {
        ++ray.lti;

        ray.ci[ray.lti]  = value[1];
        xi   = value[2];
        yi   = value[3];
        xdi  = value[4];
        ydi  = value[5];
        ei   = vi*(1.0+param.eps0*vi);

        // set zqi, xqi, yqi = coordinates of initial ray

        ray.zq = ray.zent;
        if ( param.units == 'm')
        {
          ray.xq = 1.e-3*xi;
          ray.yq = 1.e-3*yi;
        }
        else
        {
          ray.xq = 1.e-6*xi;
          ray.yq = 1.e-6*yi;
        }
        ray.alpha = xdi;
        ray.phi   = ydi;

        compute_initial_ray_coordinates();

        vdot = sqrt( 2.*param.eta*ei);
        sina = sin(ray.alpha);
        cosa = sqrt( 1.0-sina*sina);
        sinp = sin(ray.phi);
        cosp = sqrt( 1.0-sinp*sinp);
        ray.xqi[ray.lti] = ray.xq;
        ray.yqi[ray.lti] = ray.yq;
        ray.zqi[ray.lti] = ray.zq;
        ray.xdi[ray.lti] = vdot*sina*cosp;
        ray.ydi[ray.lti] = vdot*sina*sinp;
        ray.zdi[ray.lti] = vdot*cosa;

        ray.rct[ray.lti] = sqrt( ray.xq*ray.xq+ray.yq*ray.yq);
        ray.zct[ray.lti] = ray.zq;

        ele.iqi[ray.lti] = ele.iq;
        ele.jqi[ray.lti] = ele.jq;

        if ( param.m)
        {
          mag.iqi[ray.lti] = mag.iq;
          mag.jqi[ray.lti] = mag.jq;
        }
      }

    } while ( 1);

    ele.vcat = ele.v[ele.ip] - vi;
  }
}


// **********************************************************************
// **********************************************************************


// compute_initial_ray_coordinates for computing ray coordinates
// inside electrostatic or magnetic lens


void compute_initial_ray_coordinates()

{
  double zqe, xqe, yqe, zqm, xqm, yqm;

  ray.rq  = sqrt( ray.xq*ray.xq + ray.yq*ray.yq);

  // compute the ray position at left boundary of electrostatic lens

  if ( ray.zq <= ele.z[ele.ip])
    set_ray_position_in_el( &zqe, &xqe, &yqe, &ele.iq, &ele.jq);
  else
    compute_initial_parameters( ele.z, ele.r, ele.amap, ele.bmap,
                  &zqe, &xqe, &yqe, &ele.iq, &ele.jq, ele.ip, ele.jp);

  // set new zq, xq and yq = coordinates at electrostatic lens

  ray.zq = zqe;
  ray.xq = xqe;
  ray.yq = yqe;

  // if there is a magnetic lens (param.m = 1),
  // compute the relevant parameters for magnetic lens

  if ( param.m)  compute_initial_parameters( mag.z, mag.r, mag.amap, mag.bmap,
                  &zqm, &xqm, &yqm, &mag.iq, &mag.jq, mag.ip, mag.jp);
}


// **********************************************************************
// **********************************************************************


void set_ray_position_in_el( double *z0, double *x0, double *y0,
     int *iq, int *jq)

{
  int    i, l, loa;
  double tal, cph, sph;
  double zi, xi, yi;

  // set some variables

  tal = tan(ray.alpha);
  cph = cos(ray.phi);
  sph = sin(ray.phi);

  zi  = ray.zq;
  xi  = ray.xq;
  yi  = ray.yq;

  loa = 0;

  // set the intersection point between ray and the left boundary

  *jq = 1;
  for (i = 1; i <= ele.il; ++i)
  {
    l   = (i-1)*2 + 1;
    loa = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
          ele.z[l], ele.r[l], ele.z[l+1], ele.r[l+1]);
    if ( loa)
    {
      *iq = i;
      break;
    }

    l   = (i-1)*2 + 2;
    loa = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
          ele.z[l], ele.r[l], ele.z[l+1], ele.r[l+1]);
    if ( loa)
    {
      *iq = i;
      break;
    }
  }

  if ( loa == 0)  *iq = 0;
  else
  { 
    *z0 = zi;
    *x0 = xi;
    *y0 = yi;
  }
}


// **********************************************************************
// **********************************************************************


void compute_initial_parameters( double z[], double r[], double am[], double bm[],
     double *z0, double *x0, double *y0, int *iq, int *jq, int ip, int jp)

{
  int    il, jl, ijp, icheck, i, j, l, loa, lob, loc;
  double tal, cph, sph, z1, r1, z2, r2, u0, v0;
  double zi, xi, yi;

  // set some variables

  tal = tan(ray.alpha);
  cph = cos(ray.phi);
  sph = sin(ray.phi);

  il  = (ip-1)/2;
  jl  = (jp-1)/2;
  ijp = ip*jp;

  zi  = ray.zq;
  xi  = ray.xq;
  yi  = ray.yq;

  loa = 0;
  lob = 0;
  loc = 0;

  // check if point (ray.zq, ray.rq) is beyond the left boundary

  icheck = 0;
  for (i = 1; i < ip; ++i)
  {
    z1 = z[i] - ray.zq;
    r1 = r[i] - ray.rq;
    z2 = z[i+1] - ray.zq;
    r2 = r[i+1] - ray.rq;
    if ( (z1*r2 - z2*r1) > 0.0)
    {
      icheck = 1;
      break;
    }
  }

  // set the intersection point between ray and the left boundary

  if ( icheck == 0)
  {
    *jq = 1;
    for (i = 1; i <= il; ++i)
    {
      l   = (i-1)*2 + 1;
      loa = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
            z[l], r[l], z[l+1], r[l+1]);
      if ( loa)
      {
        *iq = i;
        break;
      }

      l   = (i-1)*2 + 2;
      loa = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
            z[l], r[l], z[l+1], r[l+1]);
      if ( loa)
      {
        *iq = i;
        break;
      }
    }
  }

  // check if point (ray.zq, ray.rq) is beyond the right boundary

  if ( loa == 0)
  {
    icheck = 0;
    for (i = ijp-ip+1; i < ijp; ++i)
    {
      z1 = z[i] - ray.zq;
      r1 = r[i] - ray.rq;
      z2 = z[i+1] - ray.zq;
      r2 = r[i+1] - ray.rq;
      if ( (z1*r2 - z2*r1) <= 0.0)
      {
        icheck = 1;
        break;
      }
    }

    // set the intersection point between ray and the right boundary

    if ( icheck == 0)
    {
      *jq = jl;
      for (i = 1; i <= il; ++i)
      {
        l   = (ijp-ip) + (i-1)*2 + 1;
        lob = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+1], r[l+1]);
        if ( lob)
        {
          *iq = i;
          break;
        }

        l   = (ijp-ip) + (i-1)*2 + 2;
        lob = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+1], r[l+1]);
        if ( lob)
        {
          *iq = i;
          break;
        }
      }
    }
  }

  // check if point (ray.zq, ray.rq) is beyond the outer boundary

  if ( loa == 0 && lob == 0)
  {
    icheck = 0;
    for (i = 1; i < ijp-2*ip; i += ip)
    {
      z1 = z[i] - ray.zq;
      r1 = r[i] - ray.rq;
      z2 = z[i+ip] - ray.zq;
      r2 = r[i+ip] - ray.rq;
      if ( (z1*r2 - z2*r1) <= 0.0)
      {
        icheck = 1;
        break;
      }
    }

    // set the intersection point between ray and the outer boundary

    if ( icheck == 0)
    {
      *iq = 1;
      for (j = 1; j <= jl; ++j)
      {
        l   = 2*(j-1)*ip + 1;
        loc = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+ele.ip], r[l+ele.ip]);
        if ( loc)
        {
          *jq = j;
          break;
        }

        l   = (2*(j-1) + 1)*ip + 1;
        loc = set_intersection_point( &zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+ele.ip], r[l+ele.ip]);
        if ( loc)
        {
          *jq = j;
          break;
        }
      }
    }
  }

  // if (ray.zq, ray.rq) is inside mesh, set iq and jq

  if ( loa == 0 && lob == 0 && loc == 0)
  {
    for (i = 1; i <= il; ++i)
    for (j = 1; j <= jl; ++j)
    {
      set_mapping_coefficients_for_one_element( am, bm, i, j, il);
      transfer_z_and_r_to_u_and_v(&u0, &v0);
      if ( fabs(u0) < 1.0001 && fabs(v0) < 1.0001)
      {
        *iq = i;
        *jq = j;
      }
    }
  }

  // set z0, x0 and y0

  *z0 = zi;
  *x0 = xi;
  *y0 = yi;
}


// **********************************************************************
// **********************************************************************


// set_intersection_point for setting coordinates of the intersection
// point between point (zq, xq, yq) and the line (z1, r1) - (z2, r2)


int set_intersection_point( double *zi, double *xi, double *yi, double tal,
    double cph, double sph, double z1, double r1, double z2, double r2)

{
  int    lo0;
  double zzq, x, y, r, tg, xy, zr1, a, b, c, d, zs1, zs2;

  // initialize lo0 to zero

  lo0 = 0;

  // when z1 = z2 and the intersection point is in the range
  // between r1 and r2, set lo0 = 1

  if ( fabs(z1-z2) < 1.e-10)
  {
    zzq = z1 - ray.zq;
    x   = ray.xq + zzq*tal*cph;
    y   = ray.yq + zzq*tal*sph;
    r   = sqrt(x*x + y*y);

    if ( (r-r1)*(r-r2) <= 0.0)
    {
      *zi = z1;
      *xi = x;
      *yi = y;
      lo0 = 1;
    }
  }

  // if the intersection point is in the range between z1 and z2, set lo0 = 1

  else

  {
    tg  = (r2-r1) / (z2-z1);
    xy  = ray.xq*cph + ray.yq*sph;
    zr1 = z1*tg - r1;
    a   = tal*tal - tg*tg;
    b   = 2.0 * (tal*(-ray.zq*tal+xy) + tg*zr1);
    c   = ray.rq*ray.rq + ray.zq*tal*(tal-2.0*xy) - zr1*zr1; 
    d   = b*b - 4.*a*c;
    if ( d >= 0.0)
    {
      zs1 = 0.5*(-b+sqrt(d)) / a;
      zs2 = 0.5*(-b-sqrt(d)) / a;
      if ( (zs1-z1)*(zs1-z2) <= 0.0)
      {
        zzq = zs1 - ray.zq;
        *xi = ray.xq + zzq * tal * cph;
        *yi = ray.yq + zzq * tal * sph;
        *zi = zs1;
        lo0 = 1;
      }
      else if ( (zs2-z1)*(zs2-z2) <= 0.0)
      {
        zzq = zs2 - ray.zq;
        *xi = ray.xq + zzq * tal * cph;
        *yi = ray.yq + zzq * tal * sph;
        *zi = zs2;
        lo0 = 1;
      }
    }
  }

  return lo0;
}


// **********************************************************************
// **********************************************************************


      // Step 2 - Set the Finite Element Coefficients


void set_fe_coefficients( void)

{
  printf( "\nStep 2 - Setting Finite Element Coefficients\n\n");

  set_area_of_each_element();

  set_fe_f_coefficients();

  set_fe_c_coefficients();

  set_fe_p_coefficients();

  reset_p_and_c_inside_electrodes();
}


// **********************************************************************
// **********************************************************************


void set_area_of_each_element( void)

{
  int i, j, k, ij, ij0, ij2;

  // loop for each element in the horizontal direction

  for (j = 1; j <= ele.jl; ++j)
  {
    ij0 = (j+j-1) * ele.ip;
    k   = (j-1) * ele.il;

    // loop for each element in the vertical direction

    for (i = 1; i <= ele.il; ++i)
    {
      ij  = ij0 + i + i - 1; // index number of upper mid-point in element
      ij2 = ij + 2;          // index number of lower mid-point in element

      if ( param.sym)
        ele.area[k+i] = 0.5*(ele.r[ij]+ele.r[ij2])
                      * calculate_line_length( ele.z[ij],  ele.r[ij],
                        ele.z[ij2], ele.r[ij2]);
      else 
        ele.area[k+i] = calculate_line_length( ele.z[ij], ele.r[ij],
                        ele.z[ij2], ele.r[ij2]);
    }
  }
}


// **********************************************************************
// **********************************************************************


double calculate_line_length( double x1, double y1, double x2, double y2)

{
  double length, dx, dy;

  dx = x2 - x1;
  dy = y2 - y1;
  length = sqrt( dx*dx + dy*dy);

  return length;
}


// **********************************************************************
// **********************************************************************


void set_fe_f_coefficients( void)

{
  int    i, j, l, m, n, k0, im, ll;
  double x, y, fz, fr, gz, gr, fz0, fr0, gz0, gr0, cj, r0, bc, sm;
  double ca[MNG+1], cb[MNG+1], cc[MNG+1], cd[MNG+1], ce[MNG+1];
  int    ind[NFES+1] = {  0,  6,  5,  3, 15, 14, 13, 24, 23, 22,
                          4,  2, 12, 11, 10, 21, 20, 19,  1,
                          9,  8,  7, 18, 17, 16, 30, 29, 27,
                         39, 38, 37, 28, 26, 36, 35, 34, 25,
                         33, 32, 31, 45, 44, 42, 43, 41, 40};

  // set multipliers for Lagrange functions at each gaussian integration point

  set_multipliers_for_lagrange_functions();

  // initiliase counter l

  l  = 0;
  ll = 1;

  // loops for each finite element

  for (j = 1; j <= ele.jl; ++j)
  {
    k0 = (j-1) * ele.il;
    for (i = 1; i <= ele.il; ++i)
    {
      // set mapping coefficinets map.a0 - map.a8 and map.b0 - map.b8
      // from ele.amap[] and ele.bmap[]

      set_mapping_coefficients_for_one_element( ele.amap, ele.bmap, i, j, ele.il);
    
      // calculate auxiliary coefficients ca, cb and cc for each gauss point

      im = 0;
      for (n = 1; n <= NG; ++n)
      {
        y   = gauss.xg[n];
        fz0 =   map.b2 + 2.0*map.b5*y;
        fr0 = -(map.a2 + 2.0*map.a5*y);
        gz0 = -(map.b1 + (map.b3+map.b7*y)*y);
        gr0 =   map.a1 + (map.a3+map.a7*y)*y;
        for (m = 1; m <= NG; ++m)
        {
          im++;
          x  = gauss.xg[m];
          fz = fz0 + (map.b3+map.b6*x+2.0*(map.b7+map.b8*x)*y)*x;
          fr = fr0 - (map.a3+map.a6*x+2.0*(map.a7+map.a8*x)*y)*x;
          gz = gz0 - 2.0*(map.b4+(map.b6+map.b8*y)*y)*x;
          gr = gr0 + 2.0*(map.a4+(map.a6+map.a8*y)*y)*x;
          cj = fz*gr - fr*gz;
          if ( param.sym)
            r0 =  map.b0 + (map.b1+map.b3*y+(map.b4+map.b6*y)*x)*x
               + (map.b2 + (map.b5+(map.b7+map.b8*x)*x)*y)*y;
          else  r0 = 1.0;
          bc = r0/cj;
          ca[im] = (fz*fz+fr*fr)*bc;
          cb[im] = (gz*gz+gr*gr)*bc;
          cc[im] = (fz*gz+fr*gr)*bc;
          cd[im] = r0 * cj;
          ce[im] = cj;
        }
      }

      // calculate finite element coefficients f

      for (n = 1; n <= NFES; ++n)
      {
        im = (ind[n]-1)*MNG;
        sm = 0.0;
        for (m = 1; m <= MNG; ++m)
        {
          im++;
          sm += ca[m]*gauss.pp[im] + cb[m]*gauss.qq[im] + cc[m]*gauss.ss[im];
        }
        ele.f[l+n] = ele.epsr[k0+i] * constant.e0 * sm;
      }

      // calculate volumes of each finite element

      sm = 0.0;
      if ( param.sym)
      {
        for (m = 1; m <= MNG; ++m)  sm += cd[m]*gauss.ww[m];
        ele.vol[ll] = 2.0*constant.pi*sm;
      }
      else
      {
        for (m = 1; m <= MNG; ++m)  sm += ce[m]*gauss.ww[m];
        ele.vol[ll] = sm;
      }
      ++ll;
      l += NFES;
    }
  }
}


// **********************************************************************
// **********************************************************************


// set_multipliers_for_lagrange_functions for setting the multipliers
// for the lagrange functions at each gaussian integration point

// xg[]   = positions of gaussian integration points
// wg[]   = gaussian weighting facotrs
// a[][]  = lagrange functions at each gauss point
// ap[][] = derivatives of lagrange functions at each gauss point
// tt[]   = a * a values at each gauss point
// pp, qq, ss[] = a * a * ap * ap values at each gauss point


void set_multipliers_for_lagrange_functions()

{
  int    i, j, k, l, m, n, ip, istart;
  double wg[NG+1], a[NL+1][NG+1], ap[NL+1][NG+1], x, c1, c2, c3, c4;

  // set the positons of gaussian integration points

  gauss.xg[1] = -0.861136311594053;
  gauss.xg[2] = -0.339981043584856;
  gauss.xg[3] = -gauss.xg[2];
  gauss.xg[4] = -gauss.xg[1];

  // set gaussian weighting factors

  wg[1] = 0.347854845137454;
  wg[2] = 0.652145154862546;
  wg[3] = wg[2];
  wg[4] = wg[1];

  // set a[][] and ap[][] at each gaussian point

  for (i = 1; i <= NG; ++i)
  {
    x = gauss.xg[i];
    a[1][i]  = 0.5*x*(x-1.0);
    a[2][i]  = 1.0 - x*x;
    a[3][i]  = 0.5*x*(x+1.0);
    ap[1][i] = x - 0.5;
    ap[2][i] = -2.0*x;
    ap[3][i] = x + 0.5;
  }

  // set values of pp, qq, ss at each gaussian point

  ip = 0;
  for (l = 1; l <= NL; ++l)
  for (k = l; k <= NL; ++k)
  for (j = 1; j <= NL; ++j)
  {
    istart = ( k > l) ? 1 : j;
    for (i = istart; i <= NL; ++i)
    for (n = 1; n <= NG; ++n)
    for (m = 1; m <= NG; ++m)
    {
      ++ip;
      c1 = ap[l][m]*a[j][n];
      c2 = a[l][m] *ap[j][n];
      c3 = ap[k][m]*a[i][n];
      c4 = a[k][m] *ap[i][n];
      gauss.pp[ip] = c1*c3*wg[m]*wg[n];
      gauss.qq[ip] = c2*c4*wg[m]*wg[n];
      gauss.ss[ip] = (c1*c4+c2*c3)*wg[m]*wg[n];
    }
  }

  // set value of tt at each gaussian point

  ip = 0;
  for (k = 1; k <= NL; ++k)
  for (j = 1; j <= NL; ++j)
  for (n = 1; n <= NG; ++n)
  for (m = 1; m <= NG; ++m)
  gauss.tt[++ip] = a[k][m]*a[j][n]*wg[m]*wg[n];

  // set values of ww of wg*wg at each gaussian point

  ip = 0;
  for (n = 1; n <= NG; ++n)
  for (m = 1; m <= NG; ++m)
  gauss.ww[++ip] = wg[m] * wg[n];
}


// **********************************************************************
// **********************************************************************


void set_mapping_coefficients_for_one_element
     ( double amap[], double bmap[], int i, int j, int il)

{
  int k;

  k = 9*((j-1)*(il+1)+i-1)+1;

  map.a0 = amap[k];
  map.a1 = amap[k+1];
  map.a2 = amap[k+2];
  map.a3 = amap[k+3];
  map.a4 = amap[k+4];
  map.a5 = amap[k+5];
  map.a6 = amap[k+6];
  map.a7 = amap[k+7];
  map.a8 = amap[k+8];

  map.b0 = bmap[k];
  map.b1 = bmap[k+1];
  map.b2 = bmap[k+2];
  map.b3 = bmap[k+3];
  map.b4 = bmap[k+4];
  map.b5 = bmap[k+5];
  map.b6 = bmap[k+6];
  map.b7 = bmap[k+7];
  map.b8 = bmap[k+8];
}


// **********************************************************************
// **********************************************************************


void set_fe_c_coefficients( void)

{
  int    ip1, jp1, itotal, it, i, j, k, l, m, n;
  double v0, v1, v2, v3, v4;

  // set some integers

  ip1    = ele.ip - 1;
  jp1    = ele.jp - 1;
  itotal = ip1*(jp1-1);
  it     = ele.il*NFES;

  // initialize coefficients ele.c0 to zero

  for (i = 1; i <= itotal; ++i)  ele.c0[i] = 0.0;

  // set coefficients c0 for mesh points adjacent to left-hand z boundary

  k = 0;
  l = 0;
  for (i = 1; i <= ele.il; ++i)
  {
    m = i + i - 1;
    j = l + ip1;
    v0 = ele.vl[m];
    v1 = ele.vl[m+1];
    v2 = ele.vl[m+2];
    
    ele.c0[l+1] = -ele.f[k+5 ]*v0 - ele.f[k+13]*v1 - ele.f[k+20]*v2;
    ele.c0[l+2] = -ele.f[k+6 ]*v0 - ele.f[k+14]*v1 - ele.f[k+21]*v2;
    ele.c0[j+1] = -ele.f[k+8 ]*v0 - ele.f[k+16]*v1 - ele.f[k+23]*v2;
    ele.c0[j+2] = -ele.f[k+9 ]*v0 - ele.f[k+17]*v1 - ele.f[k+24]*v2;

    k += NFES;

    if ( i < ele.il)
    {
      v3 = ele.vl[m+3];
      v4 = ele.vl[m+4];
      ele.c0[l+2] -= ele.f[k+4 ]*v2 + ele.f[k+12]*v3 + ele.f[k+19]*v4;
      ele.c0[j+2] -= ele.f[k+7 ]*v2 + ele.f[k+15]*v3 + ele.f[k+22]*v4;
    }
    l += 2;
  }
 
  // set values of c0 for mesh points adjacent to outer boundary
 
  k = 0;
  l = 0;
  for (i = 1; i < ele.jl; ++i)
  {
    m = i + i - 1;
    j = l + ip1;
    n = k + it;
    v0 = ele.vo[m];
    v1 = ele.vo[m+1];
    v2 = ele.vo[m+2];
    v3 = ele.vo[m+3];
    v4 = ele.vo[m+4];
    ele.c0[l+1] -= ele.f[k+5 ]*v0 + ele.f[k+26]*v1 + ele.f[k+33]*v2;
    ele.c0[l+2] -= ele.f[k+6 ]*v0 + ele.f[k+27]*v1 + ele.f[k+37]*v2;
    ele.c0[j+1] -= ele.f[k+8 ]*v0 + ele.f[k+29]*v1 + ele.f[k+41]*v2
                 + ele.f[n+2 ]*v2 + ele.f[n+12]*v3 + ele.f[n+15]*v4;
    ele.c0[j+2] -= ele.f[k+9 ]*v0 + ele.f[k+30]*v1 + ele.f[k+42]*v2
                 + ele.f[n+3 ]*v2 + ele.f[n+19]*v3 + ele.f[n+22]*v4;
    k = n;
    l += ip1 + ip1;
  }
  ele.c0[l+1] -= ele.f[k+5 ]*v2 + ele.f[k+26]*v3 + ele.f[k+33]*v4;
  ele.c0[l+2] -= ele.f[k+6 ]*v2 + ele.f[k+27]*v3 + ele.f[k+37]*v4;

  // reset values of c0 for mesh points adjacent to upper left-hand corner

  v0 = ele.vl[1];
  ele.c0[1]     += ele.f[5]*v0;
  ele.c0[2]     += ele.f[6]*v0;
  ele.c0[ip1+1] += ele.f[8]*v0;
  ele.c0[ip1+2] += ele.f[9]*v0;

  // set values of c0 for mesh points adjacent to right-hand z boundary

  k = (ele.jl-1) * it;
  l = itotal - ip1 - ip1;
  for ( i = 1; i <= ele.il; ++i)
  {
    m = i + i - 1;
    j = l + ip1;
    v1 = ele.vr[m+1];
    v2 = ele.vr[m+2];
    ele.c0[l+1] -= ele.f[k+16]*v1 + ele.f[k+17]*v2;
    ele.c0[l+2] -= ele.f[k+23]*v1 + ele.f[k+24]*v2;
    ele.c0[j+1] -= ele.f[k+34]*v1 + ele.f[k+35]*v2;
    ele.c0[j+2] -= ele.f[k+38]*v1 + ele.f[k+39]*v2;
    if ( i > 1)
    {
      v0 = ele.vr[m];
      ele.c0[l+1] -= ele.f[k+15]*v0;
      ele.c0[l+2] -= ele.f[k+22]*v0;
      ele.c0[j+1] -= ele.f[k+33]*v0;
      ele.c0[j+2] -= ele.f[k+37]*v0;
    }
    k += NFES;
    if ( i < ele.il)
    {
      v3 = ele.vr[m+3];
      v4 = ele.vr[m+4];
      ele.c0[l+2] -= ele.f[k+7 ]*v2 + ele.f[k+8 ]*v3 + ele.f[k+9 ]*v4;
      ele.c0[j+2] -= ele.f[k+28]*v2 + ele.f[k+29]*v3 + ele.f[k+30]*v4;
    }
    l += 2;
  }
}


// **********************************************************************
// **********************************************************************


void set_fe_p_coefficients()

{
  int ip1, jp1, iss, it, ka, kb, i, j;
  int m0, m1, m2, m3, m4, k0, k1, k2;

  // set various constants

  ip1 = ele.ip - 1;
  jp1 = ele.jp - 1;
  iss = (jp1-1)*ip1*NPTS;
  it  = ele.il*NFES;
  ka  = ele.il*13;
  kb  = ele.il*21;

  // initialize p to zero

  for ( i = 1; i <= iss; ++i)  ele.p[i] = 0.0;

  // loops for each element

  for (j = 1; j <= ele.jl; ++j)
  {
    m0 = (j-1)*it;
    k0 = (j-1)*(ka+kb);
    for (i = 1; i <= ele.il; ++i)
    {
      m1 = m0 + (i-1)*NFES;
      m2 = m1 + NFES;
      k1 = k0 + (i-1)*13;

      // set coefficients p

      ele.p[k1+1]  += ele.f[m1+31];
      ele.p[k1+2]  += ele.f[m1+32];
      ele.p[k1+4]  += ele.f[m1+34];
      ele.p[k1+5]  += ele.f[m1+35];
      ele.p[k1+6]  += ele.f[m1+36];
      ele.p[k1+10] += ele.f[m1+38];
      ele.p[k1+11] += ele.f[m1+39];

      if ( i > 1)
      {
        ele.p[k1+3] += ele.f[m1+33];
        ele.p[k1+9] += ele.f[m1+37];
      }

      if ( i < ele.il)
      {
        ele.p[k1+6]  += ele.f[m2+25];
        ele.p[k1+7]  += ele.f[m2+26];
        ele.p[k1+8]  += ele.f[m2+27];
        ele.p[k1+11] += ele.f[m2+28];
        ele.p[k1+12] += ele.f[m2+29];
        ele.p[k1+13] += ele.f[m2+30];
      }

      // if j < jl, set coefficients p for elements not ajacent to right boundary

      if ( j < ele.jl)
      {
        k2 = k0 +ka + (i-1)*21;
        ele.p[k2+1] += ele.f[m1+43];
        ele.p[k2+2] += ele.f[m1+44];
        ele.p[k2+9] += ele.f[m1+45];
        if ( i < ele.il)
        {
          ele.p[k2+9]  += ele.f[m2+40];
          ele.p[k2+10] += ele.f[m2+41];
          ele.p[k2+11] += ele.f[m2+42];
        }

        m3 = m1 + it;
        m4 = m3 + 45;
        ele.p[k2+1]  += ele.f[m3+10];
        ele.p[k2+2]  += ele.f[m3+11];
        ele.p[k2+4]  += ele.f[m3+13];
        ele.p[k2+5]  += ele.f[m3+14];
        ele.p[k2+7]  += ele.f[m3+16];
        ele.p[k2+8]  += ele.f[m3+17];
        ele.p[k2+9]  += ele.f[m3+18];
        ele.p[k2+13] += ele.f[m3+20];
        ele.p[k2+14] += ele.f[m3+21];
        ele.p[k2+18] += ele.f[m3+23];
        ele.p[k2+19] += ele.f[m3+24];

        if ( i > 1)
        {
          ele.p[k2+3]  += ele.f[m3+12];
          ele.p[k2+6]  += ele.f[m3+15];
          ele.p[k2+12] += ele.f[m3+19];
          ele.p[k2+17] += ele.f[m3+22];
        }

        if ( i < ele.il)
        {
          ele.p[k2+9]  += ele.f[m4+1];
          ele.p[k2+10] += ele.f[m4+2];
          ele.p[k2+11] += ele.f[m4+3];
          ele.p[k2+14] += ele.f[m4+4];
          ele.p[k2+15] += ele.f[m4+5];
          ele.p[k2+16] += ele.f[m4+6];
          ele.p[k2+19] += ele.f[m4+7];
          ele.p[k2+20] += ele.f[m4+8];
          ele.p[k2+21] += ele.f[m4+9];
        }
      }
    }
  }
}


// **********************************************************************
// **********************************************************************


void reset_p_and_c_inside_electrodes()

{
  int    ip1, jp1, i0, ka, kb;
  int    i, j, k, l, m, n, ix, jx, lx, l1, m1;
  double vn;

  // set some constants

  ip1 = ele.ip - 1;
  jp1 = ele.jp - 3;
  i0  = ip1/2;
  ka  = i0*13;
  kb  = i0*21;

  // loop for each element to reset coefficients c inside electrodes
  // reset coefficients c inside electrodes for mesh point from 1 to ip1

  k = 1;
  n = 1;
  l = n + ip1;
  for (ix = 2; ix <= ip1; ix += 2)
  {
    if ( ele.eflag[n] == '1')
    {
      vn = ele.v[n];
      ele.c0[n+1] -= ele.p[k+1]*vn;
      ele.c0[l]   -= ele.p[k+3]*vn;
      ele.c0[l+1] -= ele.p[k+4]*vn;

      if ( ix != 2)
      {
        ele.c0[n-1] -= ele.p[k-7]*vn;
        ele.c0[l-1] -= ele.p[k+2]*vn;
      }
    }
    k += 5;
    ++n;
    ++l;

    if ( ele.eflag[n] == '1')
    {
      vn = ele.v[n];
      ele.c0[n-1] -= ele.p[k-4]*vn;
      ele.c0[l-1] -= ele.p[k+4]*vn;
      ele.c0[l]   -= ele.p[k+5]*vn;

      if ( ix != 2)
      {
        ele.c0[n-2] -= ele.p[k-11]*vn;
        ele.c0[l-2] -= ele.p[k+ 3]*vn;
      }

      if ( ix != ip1)
      {
        ele.c0[n+1] -= ele.p[k+1]*vn;
        ele.c0[n+2] -= ele.p[k+2]*vn;
        ele.c0[l+1] -= ele.p[k+6]*vn;
        ele.c0[l+2] -= ele.p[k+7]*vn;
      }
    }
    k += 8;
    ++n;
    ++l;
  }

  // reset coefficients c inside electrodes
  // for mesh points from ip1+1 to the right side end

  j  = k - ka;
  i  = j - kb;
  l1 = l + ip1;
  m  = n - ip1;
  m1 = m - ip1;

  for (jx = 2; jx <= jp1; jx += 2)
  {
    for (ix = 2; ix <= ip1; ix += 2)
    {
      if ( ele.eflag[n] == '1')
      {
        vn = ele.v[n];
        ele.c0[m+1] -= ele.p[j+9]*vn;
        ele.c0[m]   -= ele.p[j+3]*vn;
        ele.c0[n+1] -= ele.p[k+1]*vn;
        ele.c0[l]   -= ele.p[k+3]*vn;
        ele.c0[l+1] -= ele.p[k+4]*vn;

        if ( ix != 2)
        {
          ele.c0[n-1] -= ele.p[k-12]*vn;
          ele.c0[m-1] -= ele.p[j-2] *vn;
          ele.c0[l-1] -= ele.p[k+2] *vn;
        }

        if ( jx != 2)
        {
          ele.c0[m1+1] -= ele.p[i+17]*vn;
          ele.c0[m1]   -= ele.p[i+6] *vn;
          if ( ix != 2) ele.c0[m1-1] -= ele.p[i-2]*vn;
        }

        if ( jx != jp1)
        {
          ele.c0[l1]   -= ele.p[k+6]*vn;
          ele.c0[l1+1] -= ele.p[k+7]*vn;
          if ( ix != 2) ele.c0[l1-1] -= ele.p[k+5]*vn;
        }
      }
      k += 8;
      j += 5;
      i += 8;
      ++n;
      ++m;
      ++l;
      ++m1;
      ++l1;

      if ( ele.eflag[n] == '1')
      {
        vn = ele.v[n];
        ele.c0[n-1] -= ele.p[k-7]*vn;
        ele.c0[m]   -= ele.p[j+5]*vn;
        ele.c0[m-1] -= ele.p[j-1]*vn;
        ele.c0[l-1] -= ele.p[k+4]*vn;
        ele.c0[l]   -= ele.p[k+5]*vn;

        if ( ix != 2)
        {
          ele.c0[n-2] -= ele.p[k-19]*vn;
          ele.c0[m-2] -= ele.p[j-6] *vn;
          ele.c0[l-2] -= ele.p[k+3] *vn;
        }

        if ( ix != ip1)
        {
          ele.c0[m+2] -= ele.p[j+16]*vn;
          ele.c0[m+1] -= ele.p[j+10]*vn;
          ele.c0[n+1] -= ele.p[k+1] *vn;
          ele.c0[n+2] -= ele.p[k+2] *vn;
          ele.c0[l+1] -= ele.p[k+6] *vn;
          ele.c0[l+2] -= ele.p[k+7] *vn;
        }

        if ( jx != 2)
        {
          ele.c0[m1]   -= ele.p[i+10]*vn;
          ele.c0[m1-1] -= ele.p[i-1] *vn;

          if ( ix != 2) ele.c0[m1-2] -= ele.p[i-9]*vn;

          if ( ix != ip1)
          {
            ele.c0[m1+2] -= ele.p[i+29]*vn;
            ele.c0[m1+1] -= ele.p[i+18]*vn;
          }
        }

        if ( jx != jp1)
        {
          ele.c0[l1-1] -= ele.p[k+9] *vn;
          ele.c0[l1]   -= ele.p[k+10]*vn;

          if ( ix != 2) ele.c0[l1-2] -= ele.p[k+8]*vn;

          if ( ix != ip1)
          {
            ele.c0[l1+1] -= ele.p[k+11]*vn;
            ele.c0[l1+2] -= ele.p[k+12]*vn;
          }
        }
      }
      k += 13;
      j += 8;
      i += 13;
      ++n;
      ++m;
      ++l;
      ++m1;
      ++l1;
    }

    for (ix = 2; ix <= ip1; ix += 2)
    {

      if ( ele.eflag[n] == '1')
      {
        vn = ele.v[n];
        ele.c0[m+1] -= ele.p[j+12]*vn;
        ele.c0[m]   -= ele.p[j+3] *vn;
        ele.c0[n+1] -= ele.p[k+1] *vn;

        if ( ix != 2)
        {
          ele.c0[n-1] -= ele.p[k-7]*vn;
          ele.c0[m-1] -= ele.p[j-7]*vn;
        }

        if ( jx != jp1)
        {
          ele.c0[l]   -= ele.p[k+3]*vn;
          ele.c0[l+1] -= ele.p[k+4]*vn;
          if ( ix != 2) ele.c0[l-1] -= ele.p[k+2]*vn;
        }
      }
      k += 5;
      j += 8;
      i += 5;
      ++n;
      ++m;
      ++l;
      ++m1;
      ++l1;

      if ( ele.eflag[n] == '1')
      {
        vn     = ele.v[n];
        ele.c0[n-1] -= ele.p[k-4]*vn;
        ele.c0[m]   -= ele.p[j+5]*vn;
        ele.c0[m-1] -= ele.p[j-4]*vn;

        if ( ix != 2)
        {
          ele.c0[n-2] -= ele.p[k-11]*vn;
          ele.c0[m-2] -= ele.p[j-14]*vn;
        }

        if ( ix != ip1)
        {
          ele.c0[m+2] -= ele.p[j+24]*vn;
          ele.c0[m+1] -= ele.p[j+15]*vn;
          ele.c0[n+1] -= ele.p[k+1] *vn;
          ele.c0[n+2] -= ele.p[k+2] *vn;
        }

        if ( jx != jp1)
        {
          ele.c0[l-1] -= ele.p[k+4]*vn;
          ele.c0[l]   -= ele.p[k+5]*vn;
          if ( ix != 2) ele.c0[l-2] -= ele.p[k+3]*vn;
        }

        if ( ix != ip1)
        {
          ele.c0[l+1] -= ele.p[k+6]*vn;
          ele.c0[l+2] -= ele.p[k+7]*vn;
        }
      }
      k += 8;
      j += 13;
      i += 8;
      ++n;
      ++m;
      ++l;
      ++m1;
      ++l1;
    }
  }

  // reset coefficients p inside electrodes for mesh points from 1 to ip1

  k = 1;
  n = 1;
  for (ix = 2; ix <= ip1; ix += 2)
  {
    if ( ele.eflag[n] == '1')
    {
      ele.c0[n] = ele.p[k]*ele.v[n];
      if ( ix != 2) ele.p[k-7] = 0.0;
      for (lx = 1; lx <= 4; ++lx)  ele.p[k+lx] = 0.0;
    }
    k += 5;
    ++n;

    if ( ele.eflag[n] == '1')
    {
      ele.c0[n]   = ele.p[k]*ele.v[n];
      ele.p[k-4] = 0.0;
      if ( ix != 2) ele.p[k-11] = 0.0;
      for (lx = 1; lx <= 7; ++lx)  ele.p[k+lx] = 0.0;
    }

    k += 8;
    ++n;
  }

  // reset coefficients p inside electrodes
  // for mesh points from ip1+1 to the right-side end

  j = k - ka;
  i = j - kb;

  for (jx = 2; jx <= jp1; jx += 2)
  {
    for (ix = 2; ix <= ip1; ix += 2)
    {
      if ( ele.eflag[n] == '1')
      {
        ele.c0[n]  = ele.p[k]*ele.v[n];
        ele.p[j+9] = 0.0;
        ele.p[j+3] = 0.0;
        if ( ix != 2)
        {
          ele.p[k-12] = 0.0;
          ele.p[j-2]  = 0.0;
        }

        if ( jx != 2)
        {
          ele.p[i+17] = 0.0;
          ele.p[i+6]  = 0.0;
          if ( ix != 2) ele.p[i-2] = 0.0;
        }

        for (lx = 1; lx <= 7; ++lx) ele.p[k+lx] = 0.0;
      }
      k += 8;
      j += 5;
      i += 8;
      ++n;

      if ( ele.eflag[n] == '1')
      {
        ele.c0[n]  = ele.p[k]*ele.v[n];
        ele.p[k-7] = 0.0;
        ele.p[j+5] = 0.0;
        ele.p[j-1] = 0.0;

        if ( ix != 2)
        {
          ele.p[k-19] = 0.0;
          ele.p[j-6]  = 0.0;
        }

        if ( ix != ip1)
        {
          ele.p[j+16] = 0.0;
          ele.p[j+10] = 0.0;
        }

        if ( jx != 2)
        {
          ele.p[i+10] = 0.0;
          ele.p[i-1]  = 0.0;
          if ( ix != 2) ele.p[i-9] = 0.0;

          if ( ix != ip1)
          {
            ele.p[i+29] = 0.0;
            ele.p[i+18] = 0.0;
          }
        }

        for (lx = 1; lx <= 12; ++lx)  ele.p[k+lx] = 0.0;
      }
      k += 13;
      j += 8;
      i += 13;
      ++n;
    }

    for (ix = 2; ix <= ip1; ix += 2)
    {
      if ( ele.eflag[n] == '1')
      {
        ele.c0[n]   = ele.p[k]*ele.v[n];
        ele.p[j+12] = 0.0;
        ele.p[j+3]  = 0.0;

        if ( ix != 2)
        {
          ele.p[k-7] = 0.0;
          ele.p[j-7] = 0.0;
        }
        for (lx = 1; lx <= 4; ++lx) ele.p[k+lx] = 0.0;
      }
      k += 5;
      j += 8;
      i += 5;
      ++n;

      if ( ele.eflag[n] == '1')
      {
        ele.c0[n]  = ele.p[k]*ele.v[n];
        ele.p[k-4] = 0.0;
        ele.p[j+5] = 0.0;
        ele.p[j-4] = 0.0;

        if ( ix != 2)
        {
          ele.p[k-11] = 0.0;
          ele.p[j-14] = 0.0;
        }

        if ( ix != ip1)
        {
          ele.p[j+24] = 0.0;
          ele.p[j+15] = 0.0;
        }

        for (lx = 1; lx <= 7; ++lx)  ele.p[k+lx] = 0.0;
      }
      k += 8;
      j += 13;
      i += 8;
      ++n;
    }
  }
}


// **********************************************************************
// **********************************************************************


           // Step 3 - Compute the Potentials and Space Charge


void compute_potentials_and_space_charge()

{
  int i, k, ip1, ic, ic0;

  printf( "\nStep 3 - Computing Potentials and Space Charge\n\n");

  compute_potential_distribution();

  if ( param.el == 0)
  {
    compute_cathode_current_densities();
    if ( ray.icutoff == 1) return;
  }

  // iteration process for solving Poisson's equation

  if ( param.lp == 'p')
  {
    do
    {
      ++param.iter;

      printf( "\nIteration %ld:\n",param.iter);

      compute_trajectories_and_space_charge( 0);

      compute_potential_distribution();

      if ( param.el == 0)
      {
        compute_cathode_current_densities();
        if ( ray.icutoff == 1)  break;
      }
    }
    while ( !converged() && param.iter < param.iterm);
  }

  // if it is space charge limited case for LMIS, write a error message

  if ( param.lmis == 'y')
  {
    ip1 = ele.ip - 1;
    ic0 = ip1*cathode.kt;
    ic  = ic0;
    for ( i = ip1; i >= cathode.it[cathode.num][1]; --i)
    {
      if ( cathode.rcc[i] > 0.0)
      for (k = 1; k <= cathode.kt; ++k)
      {
        if ( cathode.type[ic] == 'S')
        {
          printf( "\n\n");
          if ( lmis.cur > 0.0) error_message
          ( "LMIS Emission Current specified too large");
          else  error_message
          ( "LMIS Coefficient specified too large");
        }
        --ic;
      }
    }
  }

  // Save trajectories in a binary file

  if ( param.lp == 'p' && param.st && ray.icutoff != 1)
  {
    printf( "\nSave trajectories on the following binary file\n\n");
    compute_trajectories_and_space_charge( 1);
  }
}


// **********************************************************************
// **********************************************************************


void compute_potential_distribution()

{
  int i, ipjp;

  compute_incomplete_choleski_decomposition();

  insert_space_charge_terms();

  set_potential_approximation();

  solve_fe_equations_by_iccg_method();

  add_boundary_potentials_into_potential_array();

  // for the first iteration (param.iter = 0), set v0 = v
  // wheree v  is the potentials of the current  iteration
  // wheree v0 is the potentials of the previous iteration

  ipjp = ele.ip*ele.jp;
  if ( param.iter == 0)
  for (i = 1; i <= ipjp; ++i)  ele.v0[i] = ele.v[i];

  // for the consequent iteration (param.iter > 0),
  // set potentials due to space charge vsp = v - v0

  else
  for (i = 1; i <= ipjp; ++i)  ele.vsp[i] = ele.v[i] - ele.v0[i];
}


// **********************************************************************
// **********************************************************************


// compute_incomplete_choleski_decomposition for computing decomposition
// coefficients

// d[]     = decomposition coefficients (equivalent to ele.f[])
// ele.p[] = left-hand side coefficients of the finite element equations
// ip1     = number of mesh points - 1 in the radial direction
// it      = total number of mesh points to be used in potential computation


void compute_incomplete_choleski_decomposition()

{
  int    ip1, jp1, it, it9, i0, ka, kb;
  int    i, j, k, nd;
  int    loa, lob;
  double dd0, xd, eps;

  // set some constants

  ip1 = ele.ip - 1;
  jp1 = ele.jp - 3;
  it  = ip1*(jp1+1);
  it9 = it*NPTS;
  i0  = ip1/2;
  ka  = i0*13;
  kb  = i0*21;
  dd0 = 0.008;  // minimum increment for factor to be multiplied to off-diagonal terms

  // initialise all Choleski decomposition coefficients d to zero
  // (array d is set to be equivalent to array f)

  for (i = 1; i <= it9; ++i)   ele.f[i] = 0.0;

  // decompose each mesh point from 1 to it

  xd  = 1.0; // initial value of factor to be multiplied to off-diagonal terms
  do
  {
    // decompose first column

    nd  = 0;  // initialise the negative diagonal terms to zero
    lob = 1;
    decompose_first_column( xd, &nd, &lob);

    // decompose the rest columns

    k   = ka + 1;
    loa = 0;
    for (j = 2; j <= jp1; j += 2)
    decompose_two_columns( &k, ka, kb, xd, &nd, loa, &lob);

    eps = (double)nd / (double)it;
    if ( lob == 1) break;
    if ( xd > 0.05 && eps > 0.002)
    {
      xd  -= dd0;
      dd0 += dd0;
      if ( xd < 0.05) xd = 0.05;
    }
    else break;

  }
  while ( 1);
}


// **********************************************************************
// **********************************************************************


// decompose_first_column for decomposing the first column of the mesh


void decompose_first_column( double xd, int *nd, int *lob)

{
  int    i, k, l, m, n, ip1;
  double c1, c2, t;

  // decompose first mesh point

  ele.f[1] = ele.p[1];
  for (l = 2; l <= 5; ++l)
  ele.f[l] = ele.p[l]*xd/ele.f[1];

  // decompose second mesh point

  c1       = ele.f[1]*ele.f[2];
  t        = ele.p[6] - c1*ele.f[2];
  ele.f[6] = t;
  for (l = 7; l <= 13; ++l)
  ele.f[l]   = ele.p[l]*xd/t;

  ele.f[10] -= c1*ele.f[4]/t;
  ele.f[11] -= c1*ele.f[5]/t;

  // loop for each pair of points on column 1

  ip1 = ele.ip - 1;
  k   = 14;
  for (i = 4; i <= ip1; i += 2)
  {
    c1 = ele.f[k-8]*ele.f[k-7];
    t  = ele.p[k] - c1*ele.f[k-7];
    ele.f[k] = t;
    if ( t < 0.0)
    {
      *lob = 0;
      *nd += 1;
    }
    ele.f[k+1] = xd*(ele.p[k+1]-c1*ele.f[k-6])/t;
    ele.f[k+2] = xd*(ele.p[k+2]-c1*ele.f[k-3])/t;
    ele.f[k+3] = xd*(ele.p[k+3]-c1*ele.f[k-2])/t;
    ele.f[k+4] = xd*(ele.p[k+4]-c1*ele.f[k-1])/t;
    k  += 5;
    c1 = ele.f[k-5] *ele.f[k-4];
    c2 = ele.f[k-13]*ele.f[k-11];
    t  = ele.p[k] - c1*ele.f[k-4] - c2*ele.f[k-11];
    ele.f[k] = t;

    if ( t < 0.0)
    {
      *lob = 0;
      *nd += 1;
    }

    for (l = 1; l <= 7; ++l)
    ele.f[k+l] = ele.p[k+l]*xd/t;

    for (l = 3; l <= 5; ++l)
    {
      m = 6  - l;
      n = 11 - l;
      ele.f[k+l] -= (c1*ele.f[k-m]+c2*ele.f[k-n])/t;
    }
    k += 8;
  }
}


// **********************************************************************
// **********************************************************************


// decompose_two_columns for decomposing two adjacent columns of the mesh


void decompose_two_columns( int *k, int ka, int kb, double xd,
     int *nd, int loa, int *lob)

{
  int    lo, i, j, l, ip1, ix;
  double c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, t;

  // set various constants

  lo = ( *k-1 == ka) ? 1 : 0;
  ip1 = ele.ip - 1;
  j   = *k - ka;
  i   =  j - kb;

  // loop for each point of column - 1 and decompose it

  for (ix = 2; ix <= ip1; ix += 2)
  {
    c2  = ele.f[j+5]*ele.f[j+9];
    c3  = ele.f[j]  *ele.f[j+3];
    t   = ele.p[*k] - c2*ele.f[j+9] - c3*ele.f[j+3];
    ele.f[*k+1] = ele.p[*k+1] - c2*ele.f[j+10] - c3*ele.f[j+4];

    for (l = 2; l <= 7; ++l)
    ele.f[*k+l] = ele.p[*k+l]*xd;

    if ( ix > 2)
    {
      c1 = ele.f[*k-13]*ele.f[*k-12];
      c4 = ele.f[j-8]  *ele.f[j-2];
      t  = t - c1*ele.f[*k-12] - c4*ele.f[j-2];
      ele.f[*k+1] -= c1*ele.f[*k-11] + c4*ele.f[j-1];
      ele.f[*k+2] -= c1*ele.f[*k-8];
      ele.f[*k+3] -= c1*ele.f[*k-7];
      ele.f[*k+4] -= c1*ele.f[*k-6];
      ele.f[*k+5] -= c1*ele.f[*k-3];
      ele.f[*k+6] -= c1*ele.f[*k-2];
      ele.f[*k+7] -= c1*ele.f[*k-1];
    }

    if ( lo == 0)
    {
      c5 = ele.f[i+8]*ele.f[i+17];
      c6 = ele.f[i]  *ele.f[i+6];
      t -= c5*ele.f[i+17] + c6*ele.f[i+6];
      ele.f[*k+1] -= c5*ele.f[i+18] + c6*ele.f[i+7];

      if ( ix > 2)
      {
        c7 = ele.f[i-13]*ele.f[i-2];
        t -= c7*ele.f[i-2];
        ele.f[*k+1] -= c7*ele.f[i-1];
      }
    }

    ele.f[*k] = t;
    if ( t < 0.0)
    {
      *lob = 0;
      *nd += 1;
    }

    for (l = 1; l <= 7; ++l)
    ele.f[*k+l] = ele.f[*k+l] / t;

    *k += 8;
    j  += 5;
    i  += 8;
    c1 = ele.f[*k-8]*ele.f[*k-7];
    c5 = ele.f[j]   *ele.f[j+5];
    c6 = ele.f[j-5] *ele.f[j-1];
    t  = ele.p[*k] - c1*ele.f[*k-7] - c5*ele.f[j+5] - c6*ele.f[j-1];

    for (l = 1; l <= 12; ++l)
    ele.f[*k+l]   = ele.p[*k+l] * xd;

    ele.f[*k+1]  -= c5*ele.f[j+6];
    ele.f[*k+2]  -= c5*ele.f[j+7];
    ele.f[*k+3]  -= c1*ele.f[*k-6];
    ele.f[*k+4]  -= c1*ele.f[*k-5];
    ele.f[*k+5]  -= c1*ele.f[*k-4];
    ele.f[*k+8]  -= c1*ele.f[*k-3];
    ele.f[*k+9]  -= c1*ele.f[*k-2];
    ele.f[*k+10] -= c1*ele.f[*k-1];

    if ( ix > 2)
    {
      c2            = ele.f[*k-21]*ele.f[*k-19];
      c7            = ele.f[j-13] *ele.f[j-6];
      t            -= c2*ele.f[*k-19] + c7*ele.f[j-6];
      ele.f[*k+3]  -= c2*ele.f[*k-16];
      ele.f[*k+4]  -= c2*ele.f[*k-15];
      ele.f[*k+5]  -= c2*ele.f[*k-14];
      ele.f[*k+8]  -= c2*ele.f[*k-11];
      ele.f[*k+9]  -= c2*ele.f[*k-10];
      ele.f[*k+10] -= c2*ele.f[*k-9];

      if ( ix < ip1)
      {
        ele.f[*k+2] -= c2*ele.f[*k-18];
        ele.f[*k+7] -= c2*ele.f[*k-13];
      }
    }

    if ( ix < ip1)
    {
      c3           = ele.f[j+13]*ele.f[j+16];
      c4           = ele.f[j+8] *ele.f[j+10];
      t           -= c3*ele.f[j+16] + c4*ele.f[j+10];
      ele.f[*k+1] -= c3*ele.f[j+17] + c4*ele.f[j+11];
      ele.f[*k+2] -= c3*ele.f[j+18] + c4*ele.f[j+12];
    }

    if ( lo == 0)
    {
      c10          = ele.f[i]  *ele.f[i+10];
      c11          = ele.f[i-8]*ele.f[i-1];
      t           -= c10*ele.f[i+10] + c11*ele.f[i-1];
      ele.f[*k+1] -= c10*ele.f[i+11];
      ele.f[*k+2] -= c10*ele.f[i+12];

      if ( ix > 2)
      {
        c12 = ele.f[i-21]*ele.f[i-9];
        t  -= c12*ele.f[i-9];
      }

      if ( ix < ip1)
      {
        c8           = ele.f[i+21]*ele.f[i+29];
        c9           = ele.f[i+13]*ele.f[i+18];
        t           -= c8*ele.f[i+29] + c9*ele.f[i+18];
        ele.f[*k+1] -=  c8*ele.f[i+30] + c9*ele.f[i+19];
        ele.f[*k+2] -=  c8*ele.f[i+31] + c9*ele.f[i+20];
      }
    }

    ele.f[*k] = t;
    if ( t < 0.0)
    {
      *lob = 0;
      *nd += 1;
    }

    for (l = 1; l <= 12; ++l)
    ele.f[*k+l] = ele.f[*k+l] / t;
    *k += 13;
    j  += 8;
    i  += 13;
  }

  // loop for each point of column - 2 and decompose it

  if ( loa == 0)
  {
    for (ix = 2; ix <= ip1; ix += 2)
    {
      c2          = ele.f[j+8]*ele.f[j+12];
      c3          = ele.f[j]  *ele.f[j+3];
      t           = ele.p[*k] - c2*ele.f[j+12] - c3*ele.f[j+3];
      ele.f[*k+1] = ele.p[*k+1]*xd - c2*ele.f[j+13] - c3*ele.f[j+4];
      ele.f[*k+2] = ele.p[*k+2]*xd;
      ele.f[*k+3] = ele.p[*k+3]*xd - c2*ele.f[j+17] - c3*ele.f[j+6];
      ele.f[*k+4] = ele.p[*k+4]*xd - c2*ele.f[j+18] - c3*ele.f[j+7];

      if ( ix > 2)
      {
        c1           = ele.f[*k-8]*ele.f[*k-7];
        c4           = ele.f[j-13]*ele.f[j-7];
        t           -= c1*ele.f[*k-7] + c4*ele.f[j-7];
        ele.f[*k+1] -= c1*ele.f[*k-6] + c4*ele.f[j-6];
        ele.f[*k+2] -= c1*ele.f[*k-3] + c2*ele.f[j+16]
                     + c3*ele.f[j+5]  + c4*ele.f[j-3];
        ele.f[*k+3] -= c1*ele.f[*k-2] + c4*ele.f[j-2];
        ele.f[*k+4] -= c1*ele.f[*k-1] + c4*ele.f[j-1];
      }

      ele.f[*k] = t;
      if ( t < 0.0)
      {
        *lob = 0;
        *nd += 1;
      }
      for (l = 1; l <= 4; ++l)
      ele.f[*k+l] = ele.f[*k+l]/t;
 
      *k += 5;
      j  += 8;
      c1  = ele.f[*k-5]*ele.f[*k-4];
      c5  = ele.f[j]   *ele.f[j+5];
      c6  = ele.f[j-8] *ele.f[j-4];
      t   = ele.p[*k] - c1*ele.f[*k-4] - c5*ele.f[j+5] - c6*ele.f[j-4];

      ele.f[*k+1] = ele.p[*k+1]*xd - c5*ele.f[j+6];
      ele.f[*k+2] = ele.p[*k+2]*xd - c5*ele.f[j+7];
      ele.f[*k+3] = ele.p[*k+3]*xd;
      ele.f[*k+4] = ele.p[*k+4]*xd - c1*ele.f[*k-2] - c5*ele.f[j+9]
                  - c6*ele.f[j-2];
      ele.f[*k+5] = ele.p[*k+5]*xd - c1*ele.f[*k-1] - c5*ele.f[j+10]
                  - c6*ele.f[j-1];
      ele.f[*k+6] = ele.p[*k+6]*xd - c5*ele.f[j+11];
      ele.f[*k+7] = ele.p[*k+7]*xd - c5*ele.f[j+12];

      if ( ix > 2)
      {
        c2 = ele.f[*k-13]*ele.f[*k-11];
        c7 = ele.f[j-21] *ele.f[j-14];
        t -= c2*ele.f[*k-11] + c7*ele.f[j-14];

        if ( ix < ip1) ele.f[*k+2] -= c2*ele.f[*k-10] + c7*ele.f[j-13];
        ele.f[*k+3] -= c1*ele.f[*k-3] + c2*ele.f[*k-8] + c5*ele.f[j+8]
                     + c6*ele.f[j-3]  + c7*ele.f[j-11];
        ele.f[*k+4] -= c2*ele.f[*k-7] + c7*ele.f[j-10];
        ele.f[*k+5] -= c2*ele.f[*k-6] + c7*ele.f[j-9];
      }

      if ( ix < ip1)
      {
        c3 = ele.f[j+21]*ele.f[j+24];
        c4 = ele.f[j+13]*ele.f[j+15];
        t -= c3*ele.f[j+24] + c4*ele.f[j+15];

        ele.f[*k+1] -= c3*ele.f[j+25] + c4*ele.f[j+16];
        ele.f[*k+2] -= c3*ele.f[j+26] + c4*ele.f[j+17];

        if ( ix > 2) ele.f[*k+3] -= c3*ele.f[j+28];
        ele.f[*k+5] -= c3*ele.f[j+29] + c4*ele.f[j+18];
        ele.f[*k+6] -= c3*ele.f[j+30] + c4*ele.f[j+19];
        ele.f[*k+7] -= c3*ele.f[j+31] + c4*ele.f[j+20];
      }

      ele.f[*k] = t;
      if ( t < 0.0)
      {
        *lob = 0;
        *nd += 1;
      }
      for (l = 1; l <= 7; ++l)
      ele.f[*k+l] = ele.f[*k+l]/t;

      *k += 8;
      j  += 13;
    }
  }
}


// **********************************************************************
// **********************************************************************


void insert_space_charge_terms()

{
  int il1, jl1, ip1, jp1, it, il9, i, j, l, m, n, jj, l1;

  // set some constants

  il1 = ele.il - 1;
  jl1 = ele.jl - 1;
  ip1 = ele.ip - 1;
  jp1 = ele.jp - 1;
  it  = ip1*(jp1-1);
  il9 = 9*ele.il;
  l   = 0;
  n   = 0;

  // initialise c to c0

  for (i = 1; i <= it; ++i) ele.c[i] = ele.c0[i];

  // loop for each element in the horizontal direction

  for (j = 1; j <= jl1; ++j)
  {
    jj = j + j -1;
    n  = (jj-1)*ip1 + 1;

    // loop for each element in the vertical direction

    for (i = 1; i <= il1; ++i)
    {
      m           = n + ip1;
      l1          = l + il9;
      ele.c[n]   += ele.q[l+5];
      ele.c[n+1] += ele.q[l+4] + ele.q[l+15];
      ele.c[m]   += ele.q[l+8] + ele.q[l1+2];
      ele.c[m+1] += ele.q[l+7] + ele.q[l+18] + ele.q[l1+1] + ele.q[l1+12];
      l += 9;
      n += 2;
    }

    // reset coefficients c for elements adjacent to the axis

    m  = n + ip1;
    l1 = l + il9;
    ele.c[n]   += ele.q[l+5];
    ele.c[n+1] += ele.q[l+4];
    ele.c[m]   += ele.q[l+8] + ele.q[l1+2];
    ele.c[m+1] += ele.q[l+7] + ele.q[l1+1];
    l += 9;
    n += 2;
  }

  // reset coefficients c for elements adjacent to the right-hand boundary

  for (i = 1; i <= ip1; ++i)
  {
    ele.c[n]   += ele.q[l+5];
    ele.c[n+1] += ele.q[l+4] + ele.q[l+15];
    l += 9;
    n += 2;
  }
  ele.c[n]   += ele.q[l+5];
  ele.c[n+1] += ele.q[l+4];
}


// **********************************************************************
// **********************************************************************


void set_potential_approximation( void)

{
  int j, k, ip1, jp2, ka, kb, kadd;

  if ( param.iter > 1)
  {
    ip1 = ele.ip - 1;
    jp2 = ele.jp - 2;

    for (j = 1; j <= jp2; ++j)
    {
      kadd = ele.ip + j;
      kb = ip1*j;
      ka = kb - ip1 + 1;
      for (k = ka; k <= kb; ++k)  ele.v[k] = ele.v[k+kadd];
    }
  }
}


// **********************************************************************
// **********************************************************************


void solve_fe_equations_by_iccg_method()

{
  int    ip1, it, nitmax, i, nit;
  double *a1, *a2;
  double err, errmax, c1, c2, c1new;
  double a, b, vmin, vmax, dv, dvmax, vnew;

  a1 = new_double_vector( 0, arrd.ijmm+1);
  a2 = new_double_vector( 0, arrd.ijmm+1);

  // set various constants

  ip1    = ele.ip - 1;     // number of mesh points in vertical direction to be computed/
  it     = ip1*(ele.jp-2); // total number of mesh points to be compouted
  nitmax = 2500;           // maximum permitted iterations in iccg
  errmax = param.epsv;     // maximum permitted fractional error in iccg

  // compute a1 = initial residuals vector

  multiply_fe_matrix( a1, ele.v, ip1, it);
  for (i = 1; i <= it; ++i)   a1[i] = ele.c[i] - a1[i];

  // compute c = [L][d][Lt]**-1 * a1

  solve_fe_equation_from_decomposed_coefficients( ele.c, a1, ip1, it);

  // compute scalar product c1 = sum of a1 * c

  c1 = 0.0;
  for (i = 1; i <= it; ++i)   c1 += a1[i]*ele.c[i];

  // loop for each iteration

  for (nit = 1; nit <= nitmax; ++nit)
  {
    // compute a2 = finite element matrix multiplied by c

    multiply_fe_matrix( a2, ele.c, ip1, it);

    // compute scalare product c2 = sum of a2 * c

    c2 = 0.0;
    for ( i = 1; i <= it; ++i)  c2 += a2[i]*ele.c[i];

    // compute a     = c1 / c2
    //         v     = new solution
    //         a1    = new residuals
    //         vmin  = minimum element of v
    //         vmax  = maximum element of v
    //         dvmax = largest absolute change in v

    a     = c1 / c2;
    vmin  = 0.0;
    vmax  = 0.0;
    dvmax = 0.0;
    for (i = 1; i <= it; ++i)
    {
      dv   = a*ele.c[i];
      vnew = ele.v[i] + dv;

      if ( vnew < vmin)      vmin = vnew;
      else if ( vnew > vmax) vmax = vnew;
      if ( fabs(dv) > dvmax) dvmax = fabs(dv);

      ele.v[i] = vnew;
      a1[i]   -= a*a2[i];
    }

    // calculate err = fractional error in v

    err = dvmax/(vmax-vmin);
    printf( "     Computing field :   Iteration %3ld     Error%9.2e\r",
            nit, err);
    fflush( stdout);

    // if err is smaller than errmax, stop iterative computation

    if ( err <= errmax)
    {
      printf( "\n");
      break;
    }

    // compute a2 = [L][d][Lt]**-1 * a1
    
    solve_fe_equation_from_decomposed_coefficients( a2, a1, ip1, it);

    // compute new value of scalar product c1new

    c1new = 0.0;
    for (i = 1; i <= it; ++i)  c1new = c1new + a1[i]*a2[i];

    // compute new values of ele.c

    b = c1new / c1;
    for (i = 1; i <= it; ++i)  ele.c[i] = a2[i] + b*ele.c[i];
    c1 = c1new;
  }

  delete_double_vector( a1, 0);
  delete_double_vector( a2, 0);
}


// **********************************************************************
// **********************************************************************


// multiply_fe_matrix for multiplying the finite element matrix a
// by an array c


void multiply_fe_matrix( double a[], double c[], int ip1, int it)

{
  int  jp1, i0, ka, kb, k, ix, jx;
  int  lo;

  // set various constants

  jp1 = (it-ip1)/ip1;
  i0  = ip1/2;
  ka  = i0*13;
  kb  = i0*21;

  // multiply a for mesh points in the first column of mesh

  multiply_fe_matrix_for_first_column( a, c, ip1);

  // multiply array a for mesh points in the other columns of mesh

  k   = ka  + 1;
  ix  = ip1 + 1;
  for (jx = 2; jx <= jp1; jx += 2)
  {
    lo = (jx == jp1);
    multiply_fe_matrix_for_other_columns( a, c, ip1, &ix, &k, ka, kb, lo);
  }
}


// **********************************************************************
// **********************************************************************


// multiply_fe_matrix_for_first_column for multiplying the finite element
// matrix a for mesh point in the first column


void multiply_fe_matrix_for_first_column( double a[], double c[], int ip1)

{
  int   i, k, m, ix;

  // set some constants

  k  = 1;
  ix = 1;
  m  = ix + ip1;

  // multiply finite element matrix from a[1] to a[ip1]

  for (i = 2; i <= ip1; i += 2)
  {
    a[ix] = ele.p[k]*c[ix]  + ele.p[k+1]*c[ix+1]
          + ele.p[k+3]*c[m] + ele.p[k+4]*c[m+1];
    if ( i > 2) a[ix] += ele.p[k-7]*c[ix-1] + ele.p[k+2]*c[m-1];
    k += 5;
    ++ix;
    ++m;

    a[ix] = ele.p[k-4]*c[ix-1] + ele.p[k]*c[ix] 
          + ele.p[k+4]*c[m-1]  + ele.p[k+5]*c[m];
    if ( i > 2)   a[ix] += ele.p[k-11]*c[ix-2] + ele.p[k+3]*c[m-2];
    if ( i < ip1) a[ix] += ele.p[k+1]*c[ix+1]  + ele.p[k+2]*c[ix+2]
                         + ele.p[k+6]*c[m+1]   + ele.p[k+7]*c[m+2];
    k += 8;
    ++ix;
    ++m;
  }
}


// **********************************************************************
// **********************************************************************


// multiply_fe_matrix_for_other_columns for multiplying the finite element
// matrix a for mesh point other than first column


void multiply_fe_matrix_for_other_columns( double a[], double c[],
     int ip1, int *ix, int *k, int ka, int kb, int lo)

{
  int lo1, i, j, n0, n1, m0, m1, i0;

  // set various constatns

  lo1 = ( (*k-1) == ka);
  j   = *k  - ka;
  i   = j   - kb;
  n0  = *ix - ip1;
  n1  = n0  - ip1;
  m0  = *ix + ip1;
  m1  = m0  + ip1;

  // loop for each mesh point of column (1) and multiply array a

  for (i0 = 2; i0 <= ip1; i0 += 2)
  {

    a[*ix] = ele.p[j+3]*c[n0]     + ele.p[j+9]*c[n0+1] + ele.p[*k]*c[*ix]
           + ele.p[*k+1]*c[*ix+1] + ele.p[*k+3]*c[m0]  + ele.p[*k+4]*c[m0+1];

    if ( i0 > 2) a[*ix] += ele.p[j-2]*c[n0-1] + ele.p[*k-12]*c[*ix-1]
                         + ele.p[*k+2]*c[m0-1];
          
    if ( lo1 == 0)
    {
      a[*ix] += ele.p[i+6]*c[n1] + ele.p[i+17]*c[n1+1];
      if ( i0 > 2) a[*ix] += ele.p[i-2]*c[n1-1];
    }

    if ( lo == 0)
    {
      a[*ix] += ele.p[*k+6]*c[m1] + ele.p[*k+7]*c[m1+1];
      if ( i0 > 2) a[*ix] += ele.p[*k+5]*c[m1-1];
    }

    *k  += 8;
    j   += 5;
    i   += 8;
    ++*ix;
    ++n0;
    ++n1;
    ++m0;
    ++m1;

    a[*ix] = ele.p[j-1]*c[n0-1] + ele.p[j+5]*c[n0]    + ele.p[*k-7]*c[*ix-1]
           + ele.p[*k]*c[*ix]   + ele.p[*k+4]*c[m0-1] + ele.p[*k+5]*c[m0];

    if ( i0 > 2) a[*ix] += ele.p[j-6]*c[n0-2] + ele.p[*k-19]*c[*ix-2]
                         + ele.p[*k+3]*c[m0-2];

    if ( i0 < ip1) a[*ix] += ele.p[j+10]*c[n0+1]  + ele.p[j+16]*c[n0+2]
                           + ele.p[*k+1]*c[*ix+1] + ele.p[*k+2]*c[*ix+2]
                           + ele.p[*k+6]*c[m0+1]  + ele.p[*k+7]*c[m0+2];

    if ( lo1 == 0)
    {
      a[*ix] += ele.p[i-1]*c[n1-1] + ele.p[i+10]*c[n1];
      if ( i0 > 2) a[*ix]   += ele.p[i-9]*c[n1-2];
      if ( i0 < ip1) a[*ix] += ele.p[i+18]*c[n1+1] + ele.p[i+29]*c[n1+2];
    }

    if ( lo == 0)
    {
      a[*ix] += ele.p[*k+9]*c[m1-1] + ele.p[*k+10]*c[m1];
      if ( i0 > 2)   a[*ix] += ele.p[*k+8]*c[m1-2];
      if ( i0 < ip1) a[*ix] += ele.p[*k+11]*c[m1+1] + ele.p[*k+12]*c[m1+2];
    }

    *k  += 13;
    j   += 8;
    i   += 13;
    ++*ix;
    ++n0;
    ++n1;
    ++m0;
    ++m1;
  }

  // loop for each mesh point of column (2) and multiply array a

  for (i0 = 2; i0 <= ip1; i0 += 2)
  {
    a[*ix] = ele.p[j+3]*c[n0] + ele.p[j+12]*c[n0+1]
           + ele.p[*k]*c[*ix] + ele.p[*k+1]*c[*ix+1];

    if ( i0 > 2) a[*ix] += ele.p[j-7]*c[n0-1] + ele.p[*k-7]*c[*ix-1];

    if ( lo == 0)
    {
       a[*ix] += ele.p[*k+3]*c[m0] + ele.p[*k+4]*c[m0+1];
       if ( i0 > 2) a[*ix] += ele.p[*k+2]*c[m0-1];
    }

    *k  += 5;
    j   += 8;
    ++*ix;
    ++n0;
    ++m0;

    a[*ix] = ele.p[j-4]*c[n0-1]   + ele.p[j+5]*c[n0]
           + ele.p[*k-4]*c[*ix-1] + ele.p[*k]*c[*ix];

    if ( i0 > 2)   a[*ix] += ele.p[j-14]*c[n0-2]  + ele.p[*k-11]*c[*ix-2];
    if ( i0 < ip1) a[*ix] += ele.p[j+15]*c[n0+1]  + ele.p[j+24]*c[n0+2]
                           + ele.p[*k+1]*c[*ix+1] + ele.p[*k+2]*c[*ix+2];

    if ( lo == 0)
    {
       a[*ix] += ele.p[*k+4]*c[m0-1] + ele.p[*k+5]*c[m0];
       if ( i0 > 2)   a[*ix] +=  ele.p[*k+3]*c[m0-2];
       if ( i0 < ip1) a[*ix] += ele.p[*k+6]*c[m0+1] + ele.p[*k+7]*c[m0+2];
    }

    *k  += 8;
    j   += 13;
    ++*ix;
    ++n0;
    ++m0;
  }
}


// **********************************************************************
// **********************************************************************


// solve_fe_equation_from_decomposed_coefficients for solving the
// finite element equation from the decomposed coefficient d


void solve_fe_equation_from_decomposed_coefficients
     ( double c[], double a[], int ip1, int it)

{
  int jp1, i0, j0, ka, kb, ks, j, k, ix;
  int lo;

  // set some constants

  jp1 = (it-ip1)/ip1;
  i0  = ip1/2;
  j0  = jp1/2;
  ka  = i0*13;
  kb  = i0*21;
  ks  = j0*(ka+kb) + ka;

  // perform forward substitution

  iccg_forward_substitution_for_first_column( c, a, ip1);
  k   = ka  + 1;
  ix  = ip1 + 1;
  for (j = 2; j <= jp1; j += 2)
  iccg_forward_substitution_for_other_columns( c, a, ip1, &ix, &k, ka, kb);

  // divide array c by the diagonal matrix

  iccg_divide_by_diagonal_matrix( c, ip1, it);

  // perform backward substitution

  k  = ks;
  ix = it;
  iccg_backward_substitution_for_last_column( c, ip1, &ix, &k);
  ix = it - ip1 + 1;
  k  = ks - ka  + 1;
  for (j = jp1; j >= 2; j -= 2)
  {
    lo = ( j == jp1);
    iccg_backward_substitution_for_other_columns( c, ip1, &ix, &k, lo);
  }
}


// **********************************************************************
// **********************************************************************


// iccg_forward_substitution_for first_column for performing forward
// substitution for mesh points in first column in iccg procedure


void iccg_forward_substitution_for_first_column
     ( double c[], double a[], int ip1)

{
  int i, ix, k;

  ix = 1;
  k  = 1;
  for (i = 2; i <= ip1; i += 2)
  {
    c[ix] = a[ix];
    if ( i > 2) c[ix] -= ele.f[k-7]*c[ix-1];
    ++ix;
    k += 5;
    c[ix] = a[ix] - ele.f[k-4]*c[ix-1];
    if ( i > 2) c[ix] -= ele.f[k-11]*c[ix-2];
    ++ix;
    k += 8;
  }
}


// **********************************************************************
// **********************************************************************


// iccg_forward_substitution_for other_columns for performing forward
// substitution for mesh points other than first column in iccg procedure


void iccg_forward_substitution_for_other_columns( double c[], double a[],
     int ip1, int *ix, int *k, int ka, int kb)

{
  int lo1, i, j, l, n, i0;

  // set some constants

  lo1 = ( *k-1 == ka);
  j   = *k - ka;
  i   = j - kb;
  l   = *ix - ip1;
  n   = l - ip1;

  // loop for each mesh point in column (1)

  for (i0 = 2; i0 <= ip1; i0 += 2)
  {
    c[*ix] = a[*ix] - ele.f[j+9]*c[l+1] - ele.f[j+3]*c[l];
    if ( i0 > 2) c[*ix] -= ele.f[*k-12]*c[*ix-1] + ele.f[j-2]*c[l-1];

    if ( lo1 == 0)
    {
      c[*ix] -= ele.f[i+17] * c[n+1] + ele.f[i+6] * c[n];
      if ( i0 > 2) c[*ix] -= ele.f[i-2]*c[n-1];
    }

    *k  += 8;
    j   += 5;
    i   += 8;
    ++*ix;
    ++l;
    ++n;

    c[*ix] = a[*ix] - ele.f[*k-7]*c[*ix-1] - ele.f[j+5]*c[l]
       - ele.f[j-1]*c[l-1];

    if ( i0 > 2)   c[*ix] -= ele.f[*k-19]*c[*ix-2] + ele.f[j-6] *c[l-2];
    if ( i0 < ip1) c[*ix] -= ele.f[j+16]*c[l+2]    + ele.f[j+10]*c[l+1];

    if ( lo1 == 0)
    {
      c[*ix] -= ele.f[i+10]*c[n] + ele.f[i-1]*c[n-1];
      if ( i0 > 2)   c[*ix] -= ele.f[i-9] *c[n-2];
      if ( i0 < ip1) c[*ix] -= ele.f[i+29]*c[n+2] + ele.f[i+18]*c[n+1];
    }

    *k  += 13;
    j   += 8;
    i   += 13;
    ++*ix;
    ++l;
    ++n;
  }

  // loop for each mesh point in column - 2

  for (i0 = 2; i0 <= ip1; i0 += 2)
  {
    c[*ix] = a[*ix] - ele.f[j+12]*c[l+1] - ele.f[j+3]*c[l];
    if ( i0 > 2) c[*ix] -= ele.f[*k-7]*c[*ix-1] + ele.f[j-7]*c[l-1];

    *k  += 5;
    j   += 8;
    ++*ix;
    ++l;

    c[*ix] = a[*ix] - ele.f[*k-4]*c[*ix-1] - ele.f[j+5]*c[l]
           - ele.f[j-4]*c[l-1];
    if ( i0 > 2)   c[*ix] -= ele.f[*k-11]*c[*ix-2] + ele.f[j-14]*c[l-2];
    if ( i0 < ip1) c[*ix] -= ele.f[j+24]*c[l+2]    + ele.f[j+15]*c[l+1];

    *k  += 8;
    j   += 13;
    ++*ix;
    ++l;
  }
}


// **********************************************************************
// **********************************************************************


// iccg_divide_by_diagonal_matrix_for deviding array c by diagonal matrix


void iccg_divide_by_diagonal_matrix( double c[], int ip1, int it)

{
  int jp1, ix, i, j, k;

  // set some constants

  jp1 = (it-ip1)/ip1;
  ix  = 1;
  k   = 1;

  // divide values c[1] to c[ip1] by diagonal matrix

  for ( i = 2; i <= ip1; i += 2)
  {
    c[ix] = c[ix]/ele.f[k];
    k += 5;
    ++ix;
    c[ix] = c[ix]/ele.f[k];
    k += 8;
    ++ix;
  }

  // divide values c[ip1+1] to c[it] by diagonal matrix

  for (j = 2; j <= jp1; j += 2)
  {
    for (i = 2; i <= ip1; i += 2)
    {
      c[ix] = c[ix]/ele.f[k];
      k += 8;
      ++ix;
      c[ix] = c[ix]/ele.f[k];
      k += 13;
      ++ix;
    }
    for (i = 2; i <= ip1; i += 2)
    {
      c[ix] = c[ix]/ele.f[k];
      k += 5;
      ++ix;
      c[ix] = c[ix]/ele.f[k];
      k += 8;
      ++ix;
    }
  }
}


// **********************************************************************
// **********************************************************************


// iccg_backward_substitution_for last_column for performing backward
// substitution for mesh points in last column in iccg procedure


void iccg_backward_substitution_for_last_column
     ( double c[], int ip1, int *ix, int *k)

{
  int k0, k1, k2, i;

  // set some constants

  k1 = 8;
  k2 = 5;
  k0 = k1 + k2 -1;

  // loop for each mesh point in this column

  --*ix;
  *k -= k0;
  c[*ix] -= ele.f[*k+1]*c[*ix+1];

  for (i = 4; i <= ip1; i += 2)
  {
    --*ix;
    *k -= k1;
    c[*ix] -= ele.f[*k+1]*c[*ix+1] + ele.f[*k+2]*c[*ix+2];

    --*ix;
    *k -= k2;
    c[*ix] -= ele.f[*k+1]*c[*ix+1];
  }
}


// **********************************************************************
// **********************************************************************


// iccg_backward_substitution_for other_columns for performing backward
// substitution for mesh points other than last column in iccg procedure


void iccg_backward_substitution_for_other_columns
     ( double c[], int ip1, int *ix, int *k, int lo)

{
  int  i, l, n;

  // loop for each mesh point in column (1)

  l = *ix + ip1;
  n = l   + ip1;

  for (i = ip1; i >= 2; i -= 2)
  {
    *k   -= 13;
    *ix  -= 1;
    --l;
    --n;

    c[*ix] -= ele.f[*k+4]*c[l-1] + ele.f[*k+5]*c[l];
    if ( i < ip1) c[*ix] -= ele.f[*k+1]*c[*ix+1] + ele.f[*k+2]*c[*ix+2]
                          + ele.f[*k+6]*c[l+1]   + ele.f[*k+7]*c[l+2];
    if ( i > 2)   c[*ix] -= ele.f[*k+3]*c[l-2];

    if ( lo == 0)
    {
      c[*ix] -= ele.f[*k+9]*c[n-1] + ele.f[*k+10]*c[n];
      if ( i < ip1) c[*ix] -= ele.f[*k+11]*c[n+1] + ele.f[*k+12]*c[n+2];
      if ( i > 2)   c[*ix] -= ele.f[*k+8]*c[n-2];
    }

    *k  -= 8;
    --*ix;
    --l;
    --n;

    c[*ix] -= ele.f[*k+1]*c[*ix+1] + ele.f[*k+3]*c[l]
            + ele.f[*k+4]*c[l+1];
    if ( i > 2) c[*ix] -= ele.f[*k+2]*c[l-1];

    if ( lo == 0)
    {
      c[*ix] -= ele.f[*k+6]*c[n] + ele.f[*k+7]*c[n+1];
      if ( i > 2) c[*ix] -= ele.f[*k+5]*c[n-1];
    }
  }

  // loop for each mesh point in column (2)

  for (i = ip1; i >= 2; i -= 2)
  {
    *k  -= 8;
    --*ix;
    --l;

    c[*ix] -= ele.f[*k+4]*c[l-1] + ele.f[*k+5]*c[l];
    if ( i < ip1) c[*ix] -= ele.f[*k+1]*c[*ix+1] + ele.f[*k+2]*c[*ix+2]
                          + ele.f[*k+6]*c[l+1]   + ele.f[*k+7]*c[l+2];
    if ( i > 2)   c[*ix] -= ele.f[*k+3]*c[l-2];

    *k  -= 5;
    --*ix;
    --l;

    c[*ix] -= ele.f[*k+1]*c[*ix+1] + ele.f[*k+3]*c[l]
            + ele.f[*k+4]*c[l+1];
    if ( i > 2) c[*ix] -= ele.f[*k+2]*c[l-1];
  }
}


// **********************************************************************
// **********************************************************************


void add_boundary_potentials_into_potential_array()

{
  int i, j, k, ka, kb, kadd, ip1, jp2, i0, j0, k0, kc, k1;

  // copy elements of solution into appropriate elements of ele.v

  ip1 = ele.ip - 1;
  jp2 = ele.jp - 2;
  for (j = jp2; j>= 1; --j)
  {
    kadd = ele.ip + j;
    kb = ip1 * j;
    ka = kb - ip1 + 1;
    for (k = ka; k <= kb; ++k)  ele.v[k+kadd] = ele.v[k];
  }

  // copy elements of ele.vl and ele.vr into appropriate elements of ele.v

  kadd = (ele.jp-1) * ele.ip;
  for (i = 1; i <= ele.ip; ++i)
  {
    ele.v[i]      = ele.vl[i];
    ele.v[i+kadd] = ele.vr[i];
  }

  // copy elements of ele.vo into appropriate elements of ele.v

  k = 1;
  for (j = 2; j <= ele.jp; ++j)
  {
    k += ele.ip;
    ele.v[k] = ele.vo[j];
  }

  // copy elements inside electrodes into approriate elements of ele.v

  for (j = 1; j <= ele.il; ++j)
  for (i = 1; i <= ele.il; ++i)
  {
    k  = (j-1)*ele.il + i;
    if ( ele.iflag[k] == 10)
    {
      i0 = i + i - 1;
      j0 = j + j - 1;
      k0 = (j0-1)*ele.ip + i0;
      k1 = k0 + ele.ip + ele.ip;
      kc = k0 + ele.ip + 1;
      ele.v[k0]   = ele.v[kc];
      ele.v[k0+1] = ele.v[kc];
      ele.v[k0+2] = ele.v[kc];
      ele.v[kc-1] = ele.v[kc];
      ele.v[kc+1] = ele.v[kc];
      ele.v[k1]   = ele.v[kc];
      ele.v[k1+1] = ele.v[kc];
      ele.v[k1+2] = ele.v[kc];
    }
  }
}


// **********************************************************************
// **********************************************************************


void compute_cathode_current_densities( void)

{
  // for param.iter = 0, compute the fields on cathode ec0,
  // potentials vc0 in front of cathode, and current densities on cathode

  if ( param.iter == 0)
  {
    set_cumulative_lengths_on_cathode();
    set_cathode_fields( ele.v0, cathode.ec0, cathode.vc0);
    compute_current_densities_on_cathode( cathode.ec0, cathode.vc0);
    if ( param.lp == 'p')  reset_current_densities_on_cathode();
  }

  // for param.iter > 0, compute increment of ec and vc
  // and get new current densities on cathode
  // by adjusting potentials due to space charge

  else  adjust_vsp_for_new_current_densities();

  // if param.sc = 't', compute the cathdoe current densities
  // and cathode currents for each ray tube

  if ( param.sc == 't')  compute_current_density_for_ray_tubes();
}


// **********************************************************************
// **********************************************************************


void set_cumulative_lengths_on_cathode()

{
  int    i, ip1, ic0, ic, k;
  double darc, rc0, za0, zb0, ra0, rb0, wid, warc, factor;
  double rk, zm, rm, dz, dr, dl, d0, signrc, z0, r0, alpha, alphaa, alphab;

  // initialize some parameters

  ip1  = ele.ip - 1;
  ic0  = ip1*cathode.kt;
  ic   = ic0;

  warc = 0.0;
  cathode.arc[ic0+1] = 0.0;
  cathode.rc[ic0+1]  = 0.0;
  cathode.iqc[ic0+1] = ele.il;
  cathode.vqc[ic0+1] = 1.0;
  cathode.sis[ic0+1] = 0.0;

  // loops for each small element along the cathode surface

  // calculate area for each small element

  for (i = ip1; i >= 1; --i)
  {
    rc0 = cathode.rcc[i];
    za0 = ele.z[i+1];
    zb0 = ele.z[i];
    ra0 = ele.r[i+1];
    rb0 = ele.r[i];
    wid = calculate_line_length(za0, ra0, zb0, rb0)/(double)cathode.kt;

    for (k = 1; k <= cathode.kt; ++k)
    {
      // set rk = radial coordinate at centre of small element

      factor = ((double)k-0.5)/(double)cathode.kt;

      if ( rc0 == 0.0)  rk = ra0 + factor*(rb0-ra0);
      else
      {
        zm = 0.5*(za0+zb0);
        rm = 0.5*(ra0+rb0);
        dz = zb0 - zm;
        dr = rb0 - rm;
        dl = sqrt( dz*dz+dr*dr);
        d0 = rc0*rc0 - dl*dl;
        if ( d0 < 0.0)  error_message( "Cathode radius of curvature too small");
        else  d0 = sqrt( d0);
        signrc = ( rc0 > 0.0)  ? 1.0  : -1.0;
        z0 = zm - d0*dr*signrc/dl;
        r0 = rm + d0*dz*signrc/dl;

        alphaa = atan2( fabs(ra0-r0), fabs(za0-z0));
        alphab = atan2( fabs(rb0-r0), fabs(zb0-z0));

        if ( fabs(alphab-alphaa) > constant.pi)
        {
          if ( alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        rk    = r0 + rc0*signrc*sin(alpha);
      }

      // calculate area of each element

      cathode.si[ic]  = ( param.sym) ? 2.*constant.pi*rk*wid : wid;
      cathode.sis[ic] = cathode.sis[ic+1] + cathode.si[ic];

      // calculate cumulative arc length

      warc += wid;
      cathode.arc[ic] = warc;

      // set radius, number of element and portion in each mesh

      cathode.rc[ic]  = rk;
      if ( 2*(i/2) == i)
        cathode.vqc[ic] = 0.0 - (double)( cathode.kt-k)/(double)cathode.kt;
      else
        cathode.vqc[ic] = 1.0 - (double)( cathode.kt-k)/(double)cathode.kt;

      cathode.iqc[ic] = (i+1)/2;

      --ic;
    }
  }

  // set ray.sem[] = cumulative lengths for each mesh line along cathode

  ray.sem[ele.ip] = 0.0;
  for (i = ip1; i >= 1; --i)
  {
    k          = i*cathode.kt;
    darc       = cathode.kt*(cathode.arc[k-1]-cathode.arc[k]);
    ray.sem[i] = ray.sem[i+1] + darc;
  }
}


// **********************************************************************
// **********************************************************************


// set_cathode_fields for setting the electrostatic fields on the cathode
// using the potentials on the second mesh line in front of the cathode


void set_cathode_fields( double v[], double ec[], double vc[])

{
  int    ip1, ic0, ic, idiode, i, i1, k;
  double rc0, rci, za0, zb0, ra0, rb0, za1, zb1, ra1, rb1, va1, vb1, h0;
  double z01, r01, z0n, r0n, zm, rm, dz, dr, dl, d0, signrc, z0, r0,
         alphaa, alphab, alpha, factor;
  double h1x, h2x, v1x, v2x, h, vax;

  // loop for each semi-element on the cathode

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic  = ic0;
  idiode = ( param.sym) ? ele.ip + ele.ip : ele.ip;

  for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
  {
    rc0 = cathode.rcc[i];

    // set coordinates and potentials for the i-th semi-element

    za0 = ele.z[i+1];
    zb0 = ele.z[i];
    ra0 = ele.r[i+1];
    rb0 = ele.r[i];

    i1  = i + idiode;
    za1 = ele.z[i1+1];
    zb1 = ele.z[i1];
    ra1 = ele.r[i1+1];
    rb1 = ele.r[i1];

    va1 = ele.v[i1+1] - ele.vcat;
    vb1 = ele.v[i1] - ele.vcat;

    // if rc0 != 0, set rci = radius of curvature for the mesh line
    // in front of cathode

    if ( rc0 != 0.0)
    {
      zm = 0.5*(za0+zb0);
      rm = 0.5*(ra0+rb0);
      dz = zb0 - zm;
      dr = rb0 - rm;
      dl = sqrt( dz*dz+dr*dr);
      d0 = rc0*rc0-dl*dl;
      if ( d0 < 0.0)  error_message( "Cathode radius of culvature too small");
      else  d0 = sqrt( d0);
      signrc = ( rc0 > 0.0)  ? 1.0 : -1.0;

      z0 = zm - d0*dr*signrc/dl;
      r0 = rm + d0*dz*signrc/dl;

      rci = 0.5*signrc*(calculate_line_length( z0, r0, za1, ra1)
          + calculate_line_length( z0, r0, zb1, rb1));
    }

    // loop for each small diode in semi-element

    for (k = 1; k <= cathode.kt; ++k)
    {
      factor = ((double)k-0.5)/(double)cathode.kt;

      // define the position of the small diode using two ways
      // (1) define a planar diode as a part of semi-element
      // (2) define a planar diode using a line normal to the cahtode
      // if the mesh element adjacent to the cathode has a normal shape,
      // these two methods give the same results

      // first method

      // straight section

      if ( rc0 == 0.0)
      {
        // for z01, r01 on the cathode

        z01 = za0 + factor*(zb0-za0);
        r01 = ra0 + factor*(rb0-ra0);

        // for z0n, r0n on the anode

        z0n = za1 + factor*(zb1-za1);
        r0n = ra1 + factor*(rb1-ra1);
      }

      // spherical arc section

      else
      {
        // for z01, r01 on the cathode

        alphaa = arctan2( ra0-r0, za0-z0);
        alphab = arctan2( rb0-r0, zb0-z0);

        if ( fabs(alphab-alphaa) >= constant.pi)
        {
          if ( alphaa < alphab)  alphaa += 2.*constant.pi;
          else alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        z01   = z0 + rc0*signrc*cos(alpha);
        r01   = r0 + rc0*signrc*sin(alpha);

        // for z0n, r0n on the anode

        alphaa = arctan2( ra1-r0, za1-z0);
        alphab = arctan2( rb1-r0, zb1-z0);

        if ( fabs(alphab-alphaa) > constant.pi)
        {
          if ( alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        z0n   = z0 + rci*signrc*cos(alpha);
        r0n   = r0 + rci*signrc*sin(alpha);
      }

      h1x = calculate_line_length( z01, r01, z0n, r0n);
      v1x = va1 + factor*(vb1-va1);

      // second method

      // set (z01, r01) and (z0n, r0n) as the coordinates for two points
      // on the line normal to the cathode

      // straight line section

      if ( rc0 == 0.0)
      {
        z01 = za0 + factor*(zb0-za0);
        r01 = ra0 + factor*(rb0-ra0);

        dz  = zb0 - za0;
        dr  = rb0 - ra0;
        dl  = sqrt( dz*dz+dr*dr);
        h0  = calculate_line_length( za0, ra0, zb0, zb1);
        z0n = z01 + h0*dr/dl;
        r0n = r01 - h0*dz/dl;
      }

      // spherical arc section

      else

      {
        alphaa = arctan2( ra0-r0, za0-z0);
        alphab = arctan2( rb0-r0, zb0-z0);

        if ( fabs(alphab-alphaa) > constant.pi)
        {
          if ( alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        z01   = z0 + rc0*signrc*cos(alpha);
        r01   = r0 + rc0*signrc*sin(alpha);

        z0n   = z0 + rci*signrc*cos(alpha);
        r0n   = r0 + rci*signrc*sin(alpha);
      }

      set_intersection_between_mesh_and_normal_line
        ( &h2x, &v2x, z01, r01, z0n, r0n, v, idiode);
      if ( rc0 != 0.0) h2x = calculate_line_length( z01, r01, z0n, r0n);

      // compare h1x and h2x from these two computations
      // choose the value for the smaller h

      if ( h2x < h1x)
      {
        h   = h2x;
        vax = v2x;
      }
      else
      {
        h   = h1x;
        vax = v1x;
      }

      vc[ic] = vax;
      ec[ic] = (param.sym && rc0 > 0.0) ? vax*(rc0+h)/(rc0*h) : vax/h;
      cathode.hc[ic] = h;
      
      --ic;
    }
  }
}


// **********************************************************************
// **********************************************************************


void set_intersection_between_mesh_and_normal_line
     ( double *hx, double *vx, double x1, double y1,
       double x2, double y2, double v[], int imesh)

{
  int    i, i1;
  double x3, y3, x4, y4, xc, yc, h3c, h4c;

  // loop along the mesh column

  for (i = 1; i < ele.ip; ++i)
  {
    i1 = i + imesh;
    x3 = ele.z[i1];
    y3 = ele.r[i1];
    x4 = ele.z[i1+1];
    y4 = ele.r[i1+1];
    set_intersection_coordinates_between_two_lines
      ( &xc, &yc, x1, y1, x2, y2, x3, y3, x4, y4);

    if ( (x3-xc)*(x4-xc) <= 0.0 && (y3-yc)*(y4-yc) <= 0.0)
    {
      *hx = sqrt( (x1-xc)*(x1-xc)+(y1-yc)*(y1-yc));
      h3c = sqrt( (x3-xc)*(x3-xc)+(y3-yc)*(y3-yc));
      h4c = sqrt( (x4-xc)*(x4-xc)+(y4-yc)*(y4-yc));
      *vx = v[i1] + (v[i1+1]-v[i1])*h3c/(h3c+h4c) - ele.vcat;
      break;
    }
  }
}


// **********************************************************************
// **********************************************************************


void compute_current_densities_on_cathode( double ec[], double vc[])

{
  int    ip1, ic0, ic, i, k;
  double cur, factor;

  // initialise some parameters

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic  = ic0;
  cur = 0.0;

  for (i = 1; i <= ic0; ++i)
  {
    cathode.cj[i]  = 0.0;
    cathode.ci[i]  = 0.0;
    cathode.kst[i] = 0;
  }

  // loops for each small element along the cathode surface
  // calculate current density cj and current ci for each small element

  for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
  {
    for (k = 1; k <= cathode.kt; ++k)
    {
      cathode.cj[ic] = calculate_cathode_current_density( ec[ic], vc[ic], i, ic);
      cur           += cathode.cj[ic]*cathode.si[ic];
      cathode.ci[ic] = cur;

      --ic;
    }
  }

  // for LMIS and fixed emission current, reset cathode.cj and cathode.ci
  // and compute the LMIS coefficient lmis.coefx

  if ( param.lmis == 'y' && lmis.icur && cathode.ci[ic+1] > 0.0)
  {
    factor     = lmis.cur/cathode.ci[ic+1];
    lmis.coefx = factor*lmis.coef;

    ic = ic0;
    for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
    {
      for (k = 1; k <= cathode.kt; ++k)
      {
        cathode.cj[ic] *= factor;
        cathode.ci[ic] *= factor;
        --ic;
      }
    }
  }

  // set the emission edge

  set_emission_edge( 1.0);
}


// **********************************************************************
// **********************************************************************


double calculate_cathode_current_density( double ec, double vc, int i, int l)

{
  double cjc, cj1, cj2, cj3, cjm, cj0;
  double hem, lambda, d0, d, ad2, y, v, t, b, p, sp, dphi, c, q, sq,
         ec0, vce, vwe, cf;
  int    n, icat;

  // if vc <= 0, no emission current density

  if ( vc <= 0.0) cjc = 0.0;

  // if vc > 0, calculate cathode current density

  else

  {
    // set icat signifying which sector of cathode the computing point is at

    icat = -1;
    for (n = 1; n <= cathode.num; ++n)
      if (i >= cathode.it[n][1] && i < cathode.it[n][2])  icat = n;

    if ( icat < 0)
    {
      cjc             = 0.0;
      cathode.kst[l]  = 0;
      cathode.type[l] = 'N';
    }
    else
    {
      // for electron emission calculate cathode current density
      // using the following three formulae and set the maximum
      // value cjm as the maximum permitted cathode current density

      if ( param.electron == 'y')
      {
        // when cjab > 0.0, set cjm = cjab

        if ( cathode.cjab[icat] > 0.0)
        {
          cjm = cathode.cjab[icat];
          cathode.type[l] = 'R';
        }
 
        // else calculate the cathode current density with three formulae

        else

        {
          // cj1 - Richardson-Dushman formula

          cj1 = cathode.a[icat]*cathode.tc[icat]*cathode.tc[icat]
              * exp( -11608.7*cathode.w[icat]/cathode.tc[icat])
              * exp( 0.4403*sqrt(ec)/cathode.tc[icat]);

          // cj2 - Fowler-Nordheim formula

          if ( ec < 1.e8)  cj2 = 0.0;
          else
          {
            hem    = constant.h/sqrt( 2.0*constant.e*constant.m);
            lambda = hem/sqrt( cathode.w[icat]);
            d0     = 0.25*constant.e*ec/constant.pi;
            d      = d0*lambda;
            ad2    = cathode.a[icat]*d*d/(constant.k*constant.k);
            y      = sqrt( d0/constant.e0)/cathode.w[icat];
            v      = 1.0 - pow( y, 1.69);
            t      = 1.0 + 0.1107*pow( y, 1.33);
            b      = 2.0*v/(3.0*t);
            cj2    = ad2*exp( -b*constant.e*cathode.w[icat]/d);
          
            // set the temperature correction coefficient sp

            p      = constant.k*cathode.tc[icat]/d;
            if ( p < 1.e-3)   sp = 1.0;
            else if ( p <= 0.7)  sp = constant.pi*p/sin(constant.pi*p);
                 else            sp = 0.7*constant.pi/sin(0.7*constant.pi);

            cj2 *= sp;
          }

          // cj3 - Extended Schottky formula

          if ( ec <= 0.0)  cj3 = 0.0;
          else
          {
            dphi = sqrt( 0.25*constant.e*ec/(constant.pi*constant.e0));
            c    = constant.h*ec*sqrt( constant.e)/(2.*constant.pi*constant.pi
                 * sqrt( constant.m*dphi));
            q    = c/(constant.k*cathode.tc[icat]);

            if ( q < 1.e-3)  sq = 1.0;
            else if ( q <= 0.7)  sq = constant.pi*q/sin(constant.pi*q);
                 else            sq = 0.7*constant.pi/sin(0.7*constant.pi);

            cj3 = cj1*sq;
          }

          // set cjm = max(cj1,cj2,cj3)
          // maximum permissible cathode current density

          if ( cj1 > cj2 && cj1 > cj3)
          {
            cjm   = cj1;

            // set type = 'R' for Richardson-Dushman formula

            cathode.type[l] = 'R';
          }
          else  if ( cj2 > cj3)
          {
            cjm   = cj2;

            // set type = 'F' for field emission formula

            cathode.type[l] = 'F';
          }
          else
          {
            cjm   = cj3;

            // set type = 'R' for Richardson-Dushman formula

            if ( sq < 1.05)   cathode.type[l] = 'R';

            // set type = 'E' for the extended Schottky formula

            else cathode.type[l] = 'E';
          }
        }
      }

      // for gas ion emission using the ionisation formula

      else if ( param.gion == 'y')
      {
        b     = 4.6e7;
        c     = 7.6e-4;
        ec0   = 0.01 * ec;
        vce   = param.vion - c*sqrt(ec0);
        if ( vce < 0.0)  error_message( "Wrong gas ion emission coefficients");
        else  vce = sqrt( vce);
        vwe   = (param.vion - cathode.w[icat])/ec0;
        cjm   = 1.e4*param.aion * exp( -b*sqrt(vce)*vwe);

        // set type = 'I' for gas ion emission

        cathode.type[l] = 'I';
      }

      // for liquid metal ion emission using field-evaporation model

      if ( param.lmis == 'y')
      {
        if ( ec >= 0.0)
        {
          cf = sqrt( constant.e/(4.*constant.pi*constant.e0));
          q    = lmis.h + param.eion*lmis.vi - lmis.w - cf*sqrt( ec);
          if ( q < 0.0) q = 0.0;
          cjm  = lmis.coef*exp(-constant.e*q/(constant.k*lmis.t));
        }
        else cjm = 0.0;

        // set type = 'L' for LMIS

        cathode.type[l] = 'L';
      }

      // calculate the space charge limited cathode current density cj0
      // using the Child's law j = 4*e0*sqrt(2*eta)*vc*sqrt(vc)/(9*hc*hc)

      cj0 = 4.0*constant.e0*sqrt( 2.0*param.eta)*vc*sqrt(vc)
          / (9.0*cathode.hc[l]*cathode.hc[l]);

      // when cjm is much smaller than cj0, reset type to 'N'

      if ( cathode.type[l] == 'R' && cjm/cj0 < 0.33)
        cathode.type[l] = 'N';

      // set the actual cathode current density cjc = min(cj0, cjm)
      // set flag kst = 1 for space charge limited case

      cjc = ( cj0 < cjm) ? cj0 : cjm;
      if ( cj0 < cjm)
      {
        // set kst = 1 and type = 'S' for space charge limited case

        cathode.kst[l]  = 1;
        cathode.type[l] = 'S';
      }
    }
  }
  return cjc;
}


// **********************************************************************
// **********************************************************************


void set_emission_edge( double pedge)

{
  int    ip1, ic0, ic1, i, k, l;
  int    kc = 0;
  double cur, factor;

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic1 = (cathode.it[cathode.num][1]-1)*cathode.kt + 1; /* overall current */
  cur = cathode.ci[ic1];

  ray.icutoff = 0;

  // if cur = 0 (gun is cut-off), set cathode.ic0 = ic0 and ray.icutoff = 1

  if ( cur == 0.0)
  {
    cathode.ic0 = ic0;
    cathode.icd = ic0+1;
    cathode.cur = 0.0;
    ray.icutoff = 1;
  }

  // set edge of emission containing portion (pedge) of total current

  else

  {
    l = ic0;
    for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
    {
      for (k = 1; k <= cathode.kt; ++k)
      {
        if ( cathode.ci[l] > 0.0)
        {
          ray.icd     = i;
          cathode.icd = l+1;

          factor = (double)(k-1)/(double)cathode.kt;
          cathode.zedge_min = ele.z[i+1] + factor*(ele.z[i]-ele.z[i+1]);
          cathode.redge_min = ele.r[i+1] + factor*(ele.r[i]-ele.r[i+1]);
          goto label0;
        }
        --l;
      }
    }

    label0:
    l = ic0;
    for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
    {
      for (k = 1; k <= cathode.kt; ++k)
      {
        if ( cathode.ci[l] >= pedge*cur)
        {
          ray.ic0     = i;
          cathode.ic0 = l;
          cathode.cur = cathode.ci[l];

          factor = (double)k/(double)cathode.kt;
          cathode.zedge = ele.z[i+1] + factor*(ele.z[i]-ele.z[i+1]);
          cathode.redge = ele.r[i+1] + factor*(ele.r[i]-ele.r[i+1]);
          kc = 1;
          break;
        }
        --l;
      }
      if ( kc) break;
    }
  }

  // set ray.dsem = width of ray tube

  if ( param.iter == 0)
  {
    cathode.curold = cathode.cur;
    ray.dsem = cathode.arc[cathode.ic0]/(double)param.ltm;
  }
}


// **********************************************************************
// **********************************************************************


void adjust_vsp_for_new_current_densities()

{
  set_cathode_fields( ele.v, cathode.ec, cathode.vc);

  set_increment_of_cathode_fields();

  determine_factor_for_new_current();

  set_emission_edge( 1.0);

  set_new_potentials();

  reset_current_densities_on_cathode();

  reset_potentials_adjacent_to_cathode();
}


// **********************************************************************
// **********************************************************************


void set_increment_of_cathode_fields()

{
  int ipk, i;

  ipk = (ele.ip-1)*cathode.kt;

  for (i = 1; i <= ipk; ++i)
  {
    cathode.dec[i] = cathode.ec[i] - cathode.ec0[i];
    cathode.dvc[i] = cathode.vc[i] - cathode.vc0[i];
  }
}


// **********************************************************************
// **********************************************************************


void determine_factor_for_new_current()

{
  double curp, factor0, factor1, factorx, dfactor,
         epsilon0, epsilon1, epsilonx;

  // set initial valeus epsilon0 and epsilon1 for factor = 0 and 1

  curp = cathode.curold;  // the previous value of emission current
  factor0 = 0.0;
  set_new_cathode_fields( factor0);
  compute_current_densities_on_cathode( cathode.ec, cathode.vc);
  epsilon0 = cathode.cur;

  factor1 = 1.0;
  label:
  set_new_cathode_fields( factor1);
  compute_current_densities_on_cathode( cathode.ec, cathode.vc);
  epsilon1 = cathode.cur-factor1*curp;

  if ( epsilon1 > 0.0)
  {
    factor1 *= 2.0;
    goto label;
  }

  // set mid-value factorx between factor0 and factor1

  start:
  dfactor = factor1 - factor0;

  factorx = factor0 + 0.5*dfactor;
  set_new_cathode_fields( factorx);
  compute_current_densities_on_cathode( cathode.ec, cathode.vc);
  epsilonx = cathode.cur-factorx*curp;
  
  // check if epsilonx is less than half of required accuracy epsc

  if ( fabs(epsilonx) < 0.5*param.epsc*curp)  goto end;

  // set new region (factor0, factor1) for next optimization

  if ( epsilonx*epsilon0 < 0.0)
  {
    factor1  = factorx;
    epsilon1 = epsilonx;
    goto start;
  }

  if ( epsilonx*epsilon1 < 0.0)
  {
    factor0  = factorx;
    epsilon0 = epsilonx;
    goto start;
  }
  
  end:
  cathode.factor = factorx;

  return;
}


// **********************************************************************
// **********************************************************************


void set_new_cathode_fields( double factor)

{
  int ipk, i;

  ipk = (ele.ip-1)*cathode.kt;

  for (i = 1; i <= ipk; ++i)
  {
    cathode.ec[i] = cathode.ec0[i] + factor*cathode.dec[i];
    cathode.vc[i] = cathode.vc0[i] + factor*cathode.dvc[i];
  }
}


// **********************************************************************
// **********************************************************************


void set_new_potentials()

{
  int i, ipjp;

  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  ele.v[i] = ele.v0[i] + cathode.factor*ele.vsp[i];
}


// **********************************************************************
// **********************************************************************


void reset_current_densities_on_cathode( void)

{
  int    i, ipk;
  double cjc, cur = 0.0;

  // reset current densities with under relaxation coeffiient cathode.c

  ipk = (ele.ip-1)*cathode.kt;

  if ( fabs(cathode.err_cur) > 1.5*fabs(cathode.err_cur0))
    cathode.c *= 0.8;
  else
  if ( param.iter>=10 && fabs(cathode.err_cur)>1.25*fabs(cathode.err_cur0))
    cathode.c *= 0.8;
  else
  if ( param.iter>=20 && fabs(cathode.err_cur)>fabs(cathode.err_cur0))
    cathode.c *= 0.8;

  if ( param.iter > 0)
  {
    for (i = ipk; i >= cathode.ic0; --i)
    {
      cjc = cathode.cj[i];
      cathode.cj[i] = cathode.c*cjc + (1.0-cathode.c)*cathode.cj0[i];
      cur += cathode.cj[i]*cathode.si[i];
      cathode.ci[i] = cur;
    }

    // set the rest of current densities

    for (i = cathode.ic0; i > 1; --i)  cathode.ci[i-1] = cathode.ci[i];

    set_emission_edge( 1.0);
  }

  // set cj0 = cj

  for (i = 1; i <= ipk; ++i)  cathode.cj0[i] = cathode.cj[i];
  cathode.err_cur0 = cathode.err_cur;
}


// **********************************************************************
// **********************************************************************


// reset_potentials_adjacent_to_cathode for restting the potentials
// at mesh points adjacent to the cathode in space charge limited case


void reset_potentials_adjacent_to_cathode()

{
  int   i, ip1, ic0, ic, ipi, ipi2;
  int   kst;

  // set some integers

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic  = ic0;

  // loop for each mesh point adjacent to cathode

  for (i = ele.ip; i > ray.ic0; --i)
  {
    // check if this mesh point is in space charge limited case

    if ( i == ele.ip)
      kst = cathode.kst[ic];
    else
      kst = cathode.kst[ic+1];

    // if it is in space charge limited case,
    // reset potential using the child's law

    if ( kst)
    {
      ipi  = ele.ip+i;
      ipi2 = ele.ip+ipi;
      ele.v[ipi] = (ele.v[ipi2]-ele.vcat)*pow( 0.5, 1.3333333333) + ele.vcat;
    }
    ic -= cathode.kt;
    if ( ic < cathode.ic0)  break;
  }
}


// **********************************************************************
// **********************************************************************


// compute_current_density_for_ray_tubes for computing the cathode
// current densities and cathode currents for each ray tube


void compute_current_density_for_ray_tubes()

{
  int    i, k, l, ip1, k0;
  double *ci, *si, factori, dsem0, seml, arc0, eps;

  ci = new_double_vector( 0, arrd.lmax+1);
  si = new_double_vector( 0, arrd.lmax+1);

  ray.lti = param.ltm;
  l     = 0;                        // initialise ray number
  seml  = ray.dsem;                 // initialise cumulative length for upper point
  arc0  = cathode.arc[cathode.ic0]; // overall arc length
  eps   = 0.001*seml;               // small value
  ci[0] = 0.0;
  si[0] = 0.0;
  ray.ci[0] = 0.0;

  // loop for each semi-element along the cathode from the axis

  ip1 = ele.ip - 1;

  for (i = ip1; i >= ray.ic0; --i)
  {
    // check if the ray position is inside the i-th semi-element

    do
    {
      if ( seml > ray.sem[i]+eps)  break;
      else
      {
        // set current and current density for ray tube

        ++l;

        k0 = (i-1)*cathode.kt;

        for (k = cathode.kt; k >= 1; --k)
        {
          if ( seml <= cathode.arc[k0+k]+eps && seml >= cathode.arc[k0+k+1]-eps)
          {
            factori  = (seml-cathode.arc[k0+k+1])
                     / (cathode.arc[k0+k]-cathode.arc[k0+k+1]);
            if ( param.sym)
            {
              ci[l] = cathode.ci[k0+k+1] + factori*factori*(cathode.ci[k0+k]
                    - cathode.ci[k0+k+1]);
              si[l] = cathode.sis[k0+k+1] + factori*factori*(cathode.sis[k0+k]
                    - cathode.sis[k0+k+1]);
            }
            else
            {
              ci[l] = cathode.ci[k0+k+1] + factori*(cathode.ci[k0+k]
                    - cathode.ci[k0+k+1]);
              si[l] = cathode.sis[k0+k+1] + factori*(cathode.sis[k0+k]
                    - cathode.sis[k0+k+1]);
            }

            ray.temi[l] = cathode.type[k0+k];
            ray.kst[l]  = cathode.kst[k0+k];
            ray.ci[l]   = ci[l] - ci[l-1];
            ray.cj[l]   = ray.ci[l]/(si[l]-si[l-1]);
            break;
          }
        }

        // if l < ray.lti, increment seml

        dsem0 = ( seml+ray.dsem < arc0)  ? ray.dsem : arc0 - seml;
        if ( seml >= arc0) ray.lti = l;
        if ( l >= ray.lti)  break;
        seml += dsem0;
      }
    }
    while ( 1);

    if ( l >= ray.lti) break;
  }

  delete_double_vector( ci, 0);
  delete_double_vector( si, 0);
}


// **********************************************************************
// **********************************************************************


// set_intersection_coordinates_between_two_lines for setting intersection
// coordinates (xc, yc) between two straight lines (x1, y1, x2, y2) and
// (x3, y3, x4, y4)

void set_intersection_coordinates_between_two_lines
     ( double *xc, double *yc, double x1, double y1, double x2,
       double y2, double x3, double y3, double x4, double y4)

{
  double a, b;

  // special cases when x1 == x2, y1 == y2, x3 == x4 and y3 == y4

  if ( x1 == x2)
  {
    *xc = x1;
    if ( x3 != x4)  *yc = y3 + (y4-y3)*(*xc-x3)/(x4-x3);
    else *yc = ( x1 == x3) ? y3 : 1.e6;
  }
  else
  if ( y1 == y2)
  {
    *yc = y1;
    *xc = ( y3 == y4) ? 1.e6 : x3 + (x4-x3)*(*yc-y3)/(y4-y3);
    if ( y3 != y4)  *xc = x3 + (x4-x3)*(*yc-y3)/(y4-y3);
    else *xc = ( y1 == y3) ? x3 : 1.e6;
  }
  else
  if ( x3 == x4)
  {
    *xc = x3;
    *yc = y1 + (y2-y1)*(*xc-x1)/(x2-x1);
  }
  else if ( y3 == y4)
  {
    *yc = y3;
    *xc = x1 + (x2-x1)*(*yc-y1)/(y2-y1);
  }

  // general case

  else

  {
    a   = (x2-x1)/(y2-y1);
    b   = (x4-x3)/(y4-y3);

    if ( fabs(a-b) > 1.e-10)
    {
      *yc = (x3-x1+a*y1-b*y3)/(a-b);
      *xc = x1 + a*(*yc-y1);
    }
    else  *xc = *yc = 1.e6;
  }
}


// **********************************************************************
// **********************************************************************


// compute_trajectories_and_space_charge for computing trajectories
// using the power series method and space charge densities using
// the ray tube method


void compute_trajectories_and_space_charge( int kk)

{
  int    itraj;
  double zrx[3];

  // when kk == 1, open direct access file ray.file

  if ( kk)  ray_file = open_one_file( param.root, "ray", "wb+");

  if ( param.el == 0)  set_initial_conditions_for_trajectories( kk);

  initialize_raytrace_values();

  if ( kk == 0 && param.sc == 't')  compute_thermal_trajectory();

  for (itraj = 1; itraj <= ray.lti; ++itraj)
    compute_trajectory_and_space_charge( itraj, 1, kk);
  printf( "\n");

  // write the end sign on ray_file

  if ( kk)
  {
    zrx[1] = -1.e8;
    zrx[2] = -1.e8;
    ++ray.itstep;
    direct_access_write( ray_file, ray.itstep, ray.recl, zrx, 1, 2);
  }

  set_space_charge_densities();

  if ( param.el == 0) set_space_charge_densities_adjacent_to_cathode();

  if ( kk == 0)  set_space_charge_terms_used_in_fe_equations();
}


// **********************************************************************
// **********************************************************************


// set_initial_conditions_for_trajectories for setting the initial positions
// slopes and energies for the trajectories


void set_initial_conditions_for_trajectories( int kk)

{
  int    i, l, ip1, ip2;
  int    n, k, ic, kkt, l0, icat, n0, n1;
  double h0, uint, stc, seml, dsem0, rc0, za0, ra0, zb0, rb0, zba0, rba0,
         factor, dz, dr, dl, zm, rm, d0, z0, r0, arc0, 
         alphaa, alphab, alpha, signrc;
  double cur, dfactor;

  // set some constants

  ip1  = ele.ip - 1;
  ip2  = ele.ip + ele.ip;
  h0   = ele.z[ip2] - ele.z[ele.ip];
  arc0 = cathode.arc[cathode.ic0];

  if ( param.sc == 'm')
  {
    ic   = ip1*cathode.kt;
    kkt  = cathode.kt/arrd.kk;
  }

  // loop for each semi-element along the cathode from the axis

  ray.ci[0] = 0.0;
  l = 0;
  seml = ray.dsem;

  for (i = ip1; i >= ray.ic0; --i)
  {
    l0 = l;
    rc0 = cathode.rcc[i];  // cathode radius of curvature

    // check if it is in the emission area

    icat = 0;
    for (n = 1; n <= cathode.num; ++n)
    if ( i >= cathode.it[n][1] && i < cathode.it[n][2])  icat = n;

    if ( icat)
    {
      // set distance stc between initial positions of trajectories and cathode */

      if ( param.lp == 'l')   uint = 0.1;
      else
      {
        if ( param.sc == 't')
        {
          if ( ray.kst[l+1]) uint = 2.0;
          else               uint = ( ray.temi[l+1] == 'R') ? 1.0 : 0.1;
        }
        else
        {
          if ( cathode.kst[ic]) uint = 2.0;
          else                  uint = ( cathode.type[ic] == 'R') ? 1.0 : 0.1;
        }
      }

      // for hollow beam reset uint = 0.1

      if ( cathode.it[1][2] < ele.ip)  uint = 0.1;

      stc = uint*h0;

      // set z and r coordinates for the mesh points on the cathode

      za0 = ele.z[i+1];
      ra0 = ele.r[i+1];
      zb0 = ele.z[i];
      rb0 = ele.r[i];

      // case when param.sc = 'm'

      if ( param.sc == 'm')
      {
        if ( rc0 == 0.0)                // for flat cathode
        {
          dz   = zb0 - za0;
          dr   = rb0 - ra0;
          dl   = sqrt(dz*dz + dr*dr);

          dfactor = 1./(double)arrd.kk;
          factor  = 0.5*dfactor;
          for (k = 1; k <= arrd.kk; ++k)
          {
            ++l;
            
            zba0 = za0 + factor*dz;
            rba0 = ra0 + factor*dr;
            factor += dfactor;

            ray.zct[l]  = zba0;    // initial z coordinate on cathode
            ray.rct[l]  = rba0;    // initial r coordinate on cathode

            ray.zint[l] = zba0 + stc*dr/dl; // initial z coordinate
            ray.rint[l] = rba0 - stc*dz/dl; // initial r coordinate
            ray.sint[l] = -dz/dl;           // sine value of initial angle
          }
        }
        else                          // for spherical cathode
        {
          zm = 0.5 * (za0+zb0);
          rm = 0.5 * (ra0+rb0);
          dz = zb0 - zm;
          dr = rb0 - rm;
          dl = sqrt( dz*dz + dr*dr);
          d0 = rc0*rc0 -dl*dl;
          if ( d0 < 0.0)  error_message( "Cathode radius of curvature too small");
          else  d0 = sqrt( d0);
          signrc = ( rc0 < 0.0) ? -1.0 : 1.0;
          z0 = zm - signrc*d0*dr/dl;  // z coordinate of centre of curvature
          r0 = rm + signrc*d0*dz/dl;  // r coordinate of centre of curvature

          alphaa = arctan2( ra0-r0, za0-z0);
          alphab = arctan2( rb0-r0, zb0-z0);

          if ( fabs(alphab-alphaa) >= constant.pi)
          {
            if ( alphaa < alphab)  alphaa += 2.0*constant.pi;
            else  alphab += 2.0*constant.pi;
          }
          if ( fabs(alphab-alphaa) >= constant.pi)
            error_message( "in computing alphaa or alphab");

          dfactor = 1./(double)arrd.kk;
          factor  = 0.5*dfactor;
          for (k = 1; k <= arrd.kk; ++k)
          {
            ++l;

            alpha = alphaa + factor*(alphab-alphaa);
            factor += dfactor;

            ray.zct[l]  = z0 + signrc*rc0*cos(alpha);
            ray.rct[l]  = r0 + signrc*rc0*sin(alpha);
            ray.zint[l] = z0 + signrc*(rc0+stc)*cos(alpha);
            ray.rint[l] = r0 + signrc*(rc0+stc)*sin(alpha);
            ray.sint[l] = signrc*sin(alpha);
          }
        }
      }

      // case when param.sc = 't'

      else
      {
        // check if the trajectory is inside the i-th semi-element

        do
        {
          if ( seml > 1.0001*ray.sem[i])  break;
          else
          {
            ++l;                        // increment l
            if ( l > arrd.lmax)  break;
  
            // find the initial position of trajectory normal to the cathode
            // with a distance of stc

            factor = (seml - ray.sem[i+1])/(ray.sem[i] - ray.sem[i+1]);

            if ( rc0 == 0.0)                // for flat cathode
            {
              zba0 = za0 + factor*(zb0-za0);
              rba0 = ra0 + factor*(rb0-ra0);
              dz   = zb0 - za0;
              dr   = rb0 - ra0;
              dl   = sqrt( dz*dz + dr*dr);

              ray.zct[l]  = zba0;    // initial z coordinate on cathode
              ray.rct[l]  = rba0;    // initial r coordinate on cathode

              ray.zint[l] = zba0 + stc*dr/dl; // initial z coordinate
              ray.rint[l] = rba0 - stc*dz/dl; // initial r coordinate
              ray.sint[l] = -dz/dl;           // sine value of initial angle
            }

            else                           // for spherical cathode

            {
              zm = 0.5 * (za0+zb0);
              rm = 0.5 * (ra0+rb0);
              dz = zb0 - zm;
              dr = rb0 - rm;
              dl = sqrt( dz*dz + dr*dr);
              d0 = rc0*rc0 -dl*dl;
              if ( d0 < 0.0)  error_message( "Cathode radius of curvature too small");
              else  d0 = sqrt( d0);
              signrc = ( rc0 < 0.0) ? -1.0 : 1.0;
              z0 = zm - signrc*d0*dr/dl;  // z coordinate of centre of curvature
              r0 = rm + signrc*d0*dz/dl;  // r coordinate of centre of curvature

              alphaa = arctan2( ra0-r0, za0-z0);
              alphab = arctan2( rb0-r0, zb0-z0);

              if ( fabs(alphab-alphaa) >= constant.pi)
              {
                if ( alphaa < alphab)  alphaa += 2.0*constant.pi;
                else  alphab += 2.0*constant.pi;
              }
              if ( fabs(alphab-alphaa) >= constant.pi)
                error_message( "in computing alphaa or alphab");

              alpha  = alphaa + factor*(alphab-alphaa);

              ray.zct[l]  = z0 + signrc*rc0*cos(alpha);
              ray.rct[l]  = r0 + signrc*rc0*sin(alpha);
              ray.zint[l] = z0 + signrc*(rc0+stc)*cos(alpha);
              ray.rint[l] = r0 + signrc*(rc0+stc)*sin(alpha);
              ray.sint[l] = signrc*sin(alpha);
            }
          }

          // increment seml

          dsem0 = ( seml+ray.dsem < arc0)  ? ray.dsem : arc0 - seml;
          if ( seml < arc0 && l < ray.lti)  seml += dsem0;
             else break;
        }
        while ( 1);
      }
    }

    // if param.sc = 'm', set ray current ray.ci

    if ( param.sc == 'm')
    {
      l  = l0;
      n1 = 0;
      for (k = 1; k <= arrd.kk; ++k)
      {
        n0 = n1 + 1;
        n1 = ( k == arrd.kk) ? cathode.kt : k*kkt;
        cur = 0.0;
        for (n = n0; n <= n1; ++n)
        {
          cur += cathode.cj[ic]*cathode.si[ic];
          --ic;
        }

        if ( icat)
        {
          ++l;
          ray.ci[l] = cur;
        }
      }
    }
  }

  // for param.sc = 'm', adjust ray.ci and make total current = cathode.cur

  if ( param.sc == 'm')
  {
    ray.lti = l;

    // adjust ray.ci and make total current = cathode.cur

    if ( kk)
    {
      cur = 0.0;
      for (l = 1; l <= ray.lti; ++l)
      {
       cur += ray.ci[l];
      }
      factor = ( cur != 0.0) ? cathode.cur/cur : 1.0;
      for (l = 1; l <= ray.lti; ++l)  ray.ci[l] *= factor;
    }
  }
}


// **********************************************************************
// **********************************************************************


// initialise_raytrace_values for initialising some relevant values
// used in ray tracing


void initialize_raytrace_values()

{
  int i, j, k, iljl, ipjp;

  // initialise space charge density to zero
  // initialise flag array ele.fflag to zero

  iljl = ele.il * ele.jl;
  for (i = 1; i <= iljl; ++i)
  {
    ele.rho[i]   = 0.0;
    ele.fflag[i] = '0';
  }

  // initialise beam envelope, beam intersection point parameters

  k = 0;
  for (j = 1; j <= ele.jl; ++j)
  {
    k += ele.ip + ele.ip;
    ray.ren[j]  = 0.0;
    ele.rcr0[j] = 0.0;
    ele.zcr0[j] = ele.z[k];
    ele.scr0[j] = 0.0;
    ele.icr0[j] = ele.il;
  }

  ele.jqmax0 = ele.jl;

  // set ele.vrel for potential distribution with relativistic correction

  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  ele.vrel[i] = (ele.v[i]-ele.vcat)
              * (1.0+param.eps0*(ele.v[i]-ele.vcat));
}


// **********************************************************************
// **********************************************************************


// compute_thermal_trajectory for a thermal trajectory sigma starting
// from the centre point of cathode with transverse velocity = sktm


void compute_thermal_trajectory()

{
  double va, xout, yout, xslope, yslope;

  // set the initial position and velocity of thermal trajectory

  if ( param.el == 0)  set_initial_thermal_ray( &va);
  else                 set_initial_thermal_ray_for_lens( &va);

  if ( va > 0.0) compute_one_trajectory_by_ps_method
    ( param.sktm, ray.sigma, &xout, &yout, &xslope, &yslope, 0, 0);

  ray.sig[1] = xout;
  ray.sig[2] = yout;
  ray.sig[3] = xslope;
  ray.sig[4] = yslope;
}
 

// **********************************************************************
// **********************************************************************


// set_initial_thermal_ray for setting the initial position
// and initial velocity for thremal ray


void set_initial_thermal_ray( double *va2)

{
  int    i, j, k, ia, ib, ia1, ib1;
  double h, ss, va1, vas, vat, vi, t, ra, rb, za, zb, sina, vdot;
  int    iskip;

  // set ss = distance of initial thermal trajectory from the cathode
  //        = half of distance between cathode and first mesh column

  h   = ele.z[ele.ip+ele.ip] - ele.z[ele.ip];
  ss  = 0.5*h;

  // set the transit time from the cathode to the position ss
  // according to space charge limited or temperature limited case

  // va2 = potential on the second mesh column
  // va1 = potential on the  first mesh column
  // vas = potential on the  first mesh column for space charge limited case
  // vat = potential on the  first mesh column for temperature  limited case

  *va2 = ele.v[3*ele.ip]-ele.vcat;
  vas = *va2*pow( 0.5, 1.333333333);
  vat = 0.5*( *va2);
  va1 = ele.v[ele.ip+ele.ip]-ele.vcat;

  // if va2 > 0 and va1 > 0, compute initial conditions

  if ( *va2 > 0.0 && va1 > 0.0)
  {

    if ( fabs(va1-vas) < fabs(va1-vat)) /* space charge limited case */
    {
      vi = va1*pow( 0.5, 1.333333333);
      vi *= (1.+param.eps0*vi);
      t  = 3.0*ss/sqrt( 2.0*param.eta*vi);
    }
    else                               /* temperature limited case */
    {
      vi = 0.5*ele.vrel[2*ele.ip];
      t  = 2.0*ss/sqrt( 2.0*param.eta*vi);
    }

    // set z and r coordinates at position of ss

    ele.jq  = 1;
    ray.xq  = param.sktm*t;
    ray.yq  = 0.0;
    ray.thq = 0.0;
    ray.rq  = ray.xq;

    for (i = ele.il; i >= 1; --i)
    {
      iskip = 0;
      for (k = 1; k >= 0; --k)
      {
        ib = i + i + k;
        for (j = 1; j <= 2; ++j)
        {
          ia  = ib - 1;
          ia1 = ia + ele.ip;
          ib1 = ib + ele.ip;
          ra  = 0.5*(ele.r[ia]+ele.r[ia1]);
          rb  = 0.5*(ele.r[ib]+ele.r[ib1]);
          za  = 0.5*(ele.z[ia]+ele.z[ia1]);
          zb  = 0.5*(ele.z[ib]+ele.z[ib1]);

          if ( ray.rq >= rb && ray.rq <= ra)
          {
            ray.zq = zb + (za-zb)*(ray.rq-rb)/(ra-rb);
            ele.iq = i;
            iskip  = 1;
            break;
          }
        }
        if ( iskip) break;
      }
      if ( iskip) break;
    }

    // set z and r coordinates at position of ss

    vdot      = sqrt( 2.0*param.eta*vi+param.sktm*param.sktm);
    sina      = param.sktm/vdot;
    ray.zdotq = vdot*sqrt( 1.0-sina*sina);
    ray.xdotq = vdot*sina;
    ray.ydotq = 0.0;
  }

  // if va2 < 0 or va1 < 0, set initial conditions to zero

  else

  {
    ray.zq    = ele.z[ele.ip] + ss;
    ray.xq    = 0.0;
    ray.yq    = 0.0;
    ray.rq    = 0.0;
    ray.zdotq = 0.0;
    ray.xdotq = 0.0;
    ray.ydotq = 0.0;
    ele.iq    = ele.il;
    ele.jq    = 1;
  }

  // initialise ray.zq0, ray.rq0, ray.iexit, ray.iright, ray.ileft,
  // ray.iouter, ele.uq0, ele.jq0, mag.iq, mag.jq and ray.sigma

  ray.zq0    = ray.zq;
  ray.rq0    = ray.rq;
  ray.iexit  = 0;
  ray.iright = 0;
  ray.ileft  = 0;
  ray.iouter = 0;
  ele.uq0    = -1.0;
  ele.jq0    = 1;
  mag.iq     = mag.il;
  mag.jq     = 1;

  for (j = 1; j <= ele.jl; ++j)  ray.sigma[j] = 0.0;
}
 

// **********************************************************************
// **********************************************************************


// set_initial_thermal_ray_for_lens for setting the initial position
// and initial velocity for thremal ray for electrostatic lens


void set_initial_thermal_ray_for_lens( double *va)

{
  int j;

  // set z and r coordinates

  ray.xq  = ray.xt0;
  ray.yq  = ray.yt0;
  ray.zq  = ray.zt0;
  ray.thq = arctan2( ray.yq, ray.xq);
  ray.rq  = sqrt( ray.xq*ray.xq + ray.yq*ray.yq);

  // set velocity components

  ray.xdotq = ray.xdt0;
  ray.ydotq = ray.ydt0;
  ray.zdotq = ray.zdt0;

  *va = ( ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq)
      ? 1.0 : 0.0;

  // set the corresponding parameters

  ele.iq  = ele.iqt;
  ele.jq  = ele.jqt;

  if ( param.m)
  {
    mag.iq  = mag.iqt;
    mag.jq  = mag.jqt;
  }

  ray.zq0    = ray.zq;
  ray.rq0    = ray.rq;
  ray.iexit  = 0;
  ray.iright = 0;
  ray.ileft  = 0;
  ray.iouter = 0;
  ele.uq0    = -1.0;
  ele.jq0    = ele.jq;

  for (j = 1; j <= ele.jl; ++j)  ray.sigma[j] = 0.0;
}
 

// **********************************************************************
// **********************************************************************


// compute_one_trajectory_by_ps_method for computing a trajectory
// from the initial position till the exit plane


void compute_one_trajectory_by_ps_method
     ( double veli, double ren[], double *xout, double *yout, 
       double *xslope, double *yslope, int itraj, int kk)

{
  double *zrx, *zrx2;
  int    iflag = 1;
  int    i, istep = 4;
  int    kexit = 0;
  double zexit;

  // if kk = 1, allocate array zrx for storing z and r coordinates

  if ( kk)  zrx = new_double_vector( 0, 2*iflag*ray.nstep+2);

  ray.kexit[itraj] = 0;
  zexit = ray.zexit;

  // compute one trajectory

  do
  {
    compute_electrostatic_and_magnetic_fields( veli, ren);

    if ( ray.ihit == 1) break;
    if ( ele.iele == 0 && mag.imag == 0)
    {
      if ( param.m == 0)
      {
        if ( ele.jq >= ele.jl) ray.iright = 1;
        if ( ele.jq <  1)      ray.ileft  = 1;
        if ( ele.iq <= 1)      ray.iouter = 1;
      }
      else
      {
        if ( ele.jq >= ele.jl && mag.jq >= mag.jl) ray.iright  = 1;
        if ( ele.jq <  1)                          ray.ileft  = 1;
        if ( ele.iq <= 1 && mag.iq <= 1)           ray.iouter = 1;
      }
      break;
    }

    compute_next_step_of_trajectory_by_ps_method( zexit, itraj);

    // record the z and r coordinates on array ray.zrx

    if ( kk)
    {
      ++istep;
      if ( istep > 2*iflag*ray.nstep)
      {
        ++iflag;
        if ( iflag == 2*(iflag/2))
        {
          zrx2 = new_double_vector( 0, 2*iflag*ray.nstep+2);
          for (i = 1; i <= 2*(iflag-1)*ray.nstep; ++i)  zrx2[i] = zrx[i];
        }
        else
        {
          zrx = new_double_vector( 0, 2*iflag*ray.nstep+2);
          for (i = 1; i <= 2*(iflag-1)*ray.nstep; ++i)  zrx[i] = zrx2[i];
        }
      }

      if ( iflag != 2*(iflag/2))
      {
        zrx[istep] = ray.zq;
        ++istep;
        zrx[istep] = ray.rq;
      }
      else
      {
        zrx2[istep] = ray.zq;
        ++istep;
        zrx2[istep] = ray.rq;
      }
    }

    if ( ray.iexit == 1 && kexit == 0)
    {
      kexit  = 1;
      *xout  = ray.xq;
      *yout  = ray.yq;
      *xslope = ray.xdotq/ray.zdotq;
      *yslope = ray.ydotq/ray.zdotq;
      ray.kexit[itraj] = 1;
    }

    if ( ray.iouter == 1)  break;
    if ( ray.iright == 1)  break;
    if ( ray.ileft  == 1)  break;
    if ( ray.iexit)        break;
  }
  while ( 1);

  // set the initial coordinates on array zrx

  if ( kk)
  {
    if ( iflag != 2*(iflag/2))
    {
      zrx[1] = (double)istep;
      zrx[2] = 0.0;
      zrx[3] = ray.zrint[1];
      zrx[4] = ray.zrint[2];
    }
    else
    {
      zrx2[1] = (double)istep;
      zrx2[2] = 0.0;
      zrx2[3] = ray.zrint[1];
      zrx2[4] = ray.zrint[2];
    }

    // write z and r coordinates for each trajectory on direct access file

    ++ray.itstep;
    if ( iflag != 2*(iflag/2))
      direct_access_write( ray_file, ray.itstep, ray.recl, zrx, 1, istep);
    else
      direct_access_write( ray_file, ray.itstep, ray.recl, zrx2, 1, istep);
    ray.itstep += istep/2 - 1;
  }

  if ( kk)
  {
    delete_double_vector( zrx, 0);
    if ( iflag > 1)  delete_double_vector( zrx2, 0);
  }
}


// **********************************************************************
// **********************************************************************


// compute_electrostatic_and_magnetic_fields for computing
// both electrostatic and magnetic field components at point (zq, rq)


void compute_electrostatic_and_magnetic_fields( double veli, double ren[])

{
  int ihite = 0, ihitm = 0;

  compute_electrostatic_field_components( veli, ren, &ihite);

  if ( param.m == 1) compute_magnetic_field_components( &ihitm);

  ray.ihit = ( ihite || ihitm) ? 1 : 0;
}


// **********************************************************************
// **********************************************************************


// compute_electrostatic_field_components for computing electrostatic
// field components at point (zq, rq)


void compute_electrostatic_field_components
     ( double veli, double ren[], int *ihite)

{
  int    ichecke, imeshe, fl;
  int    nm = 0, i1, i2, j1, j2, i, j, k;
  double veng1, veng2;

  // check if point (zq, rq) is inside electrostatic source mesh

  ichecke = check_point_inside_mesh( ele.z, ele.r, ele.ip, ele.jp, &fl);

  if ( ichecke != 1)  // point is located outside the source region
  {
    ele.ez   = 0.0;
    ele.er   = 0.0;
    ele.ezz  = 0.0;
    ele.err  = 0.0;
    ele.ezr  = 0.0;
    ele.iele = 0;
    if ( fl)  *ihite = 1;
  }
  else                // point is located inside the source region
  {
    do
    {
      ele.iele = 1;
      imeshe = compute_field_components
               ( ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                 &ele.sl, &ele.uq, &ele.vq, ele.iq, ele.jq, ele.il, 1.0);

      // if point is inside mesh element (iq, jq),
      // check if trajectory hits the electrode
      // check if potential is positive
      // store the intersection point at the mid-plane of element

      if ( imeshe)
      {
        if ( ele.iflag[(ele.jq-1)*ele.il+ele.iq] >= 10)
        {
          ele.jqmax = ele.jq-1;
          *ihite    = 1;
          break;
        }

        if ( ele.vi <= 0.0)
        {
          ele.jqmax = ele.jq-1;
          *ihite = 1;
          break;
        }

        if ( ele.uq >= 0.0 && ele.uq0 <= 0.0)  set_crossing_point( ren);

        // if ele.jq = 1, adjust velocity components according to potential

        if ( veli == 0.0 && ele.jq == 1)
        {
          veng1 = 2.0*param.eta*ele.vi;
          veng2 = ray.zdotq*ray.zdotq + ray.xdotq*ray.xdotq + ray.ydotq*ray.ydotq;
          if ( veng2 > 0.0)
          {
            ray.zdotq *= sqrt( veng1/veng2);
            ray.xdotq *= sqrt( veng1/veng2);
            ray.ydotq *= sqrt( veng1/veng2);
          }
        }

        ele.uq0 = ele.uq;
        ray.zq0 = ray.zq;
        ray.rq0 = ray.rq;
        break;
      }

      // if point is not inside mesh element (iq, jq),
      // search the surrounding elements and find a new one

      else

      {
        ele.jqmax = ele.jl;
        if ( ele.uq >= 1.0001)
        {
          ++ele.jq;
          if ( ele.jq > ele.jl)
          {
            ele.jqmax = ele.jl;
            ele.iele  = 0;
            ele.jq    = ele.jl;
            break;
          }
        }
        else if ( ele.uq < -1.0001)
        {
          --ele.jq;
          if ( ele.jq < 1)
          {
            ele.jqmax = 1;
            *ihite    = 1;
            ele.jq    = 1;
            break;
          }
        }
        else if ( ele.vq > 1.0001)
        {
          --ele.iq;
          if ( ele.iq < 1)
          {
            ele.jqmax = ele.jq - 1;
            ele.iele  = 0;
            ele.iq    = 1;
            break;
          }
        }
        else if ( ele.vq < -1.0001 && ele.iq < ele.il) ++ele.iq;

        // if the element cannot be found, search the surrounding elements

        if ( ++nm > ele.il+ele.jl)
        {
          i1 = ( ele.iq > 2)         ? ele.iq-2 : 1;
          i2 = ( ele.iq < ele.il-1)  ? ele.iq+2 : ele.il;
          j1 = ( ele.jq > 2)         ? ele.jq-2 : 1;
          j2 = ( ele.jq < ele.jl-1)  ? ele.jq+2 : ele.jl;
          for (i = i1; i <= i2; ++i)
          for (j = j1; j <= j2; ++j)
          {
            k = compute_field_components
               ( ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                 &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);
            if ( k)
            {
              ele.iq = i;
              ele.jq = j;
              goto label1;
            }
          }

          // again if the element cannot be found, search the whole area

          for (i = 1; i <= ele.il; ++i)
          for (j = 1; j <= ele.jl; ++j)
          {
            k = compute_field_components
                ( ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                  &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);
            if ( k)
            {
              ele.iq = i;
              ele.jq = j;
              goto label1;
            }
          }
          error_message( "The Source-element where the ray lies not found"); 

          label1: break;
        }
      }
    }
    while ( 1);
  }
}


// **********************************************************************
// **********************************************************************


// check_point_inside_mesh for checking if point(ray.zq, ray.rq) is
// inside the electrostatic source or magentic lens mesh


int check_point_inside_mesh( double z[], double r[], int ip, int jp, int *fl)

{
  int    icheck = 0, inl = 0, inr = 0, ino = 0;
  int    i, ipjp, ijp1;
  double z1, r1, z2, r2;

  // set some integers

  ipjp  = ip*jp;
  ijp1  = ipjp - ip + 1;

  // check if point is smaller than ray.zleft

  *fl = 0;
  if ( ray.zq < ray.zleft)
  {
    *fl = 1;
    return icheck;
  }

  else

  {
    // check if point is inside the left-hand boundary

    for (i = 1; i< ip; ++i)
    {
      z1 = z[i];
      r1 = r[i];
      z2 = z[i+1];
      r2 = r[i+1];
      if ( (r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) >= 0.0)
      {
        inl = 1;
        break;
      }
    }

    // check if point is inside the right-hand boundary

    if ( inl)
    for (i = ijp1; i < ipjp; ++i)
    {
      z1 = z[i];
      r1 = r[i];
      z2 = z[i+1];
      r2 = r[i+1];
      if ( (r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) < -1.e-6*fabs(r1-r2))
      {
        inr = 1;
        break;
      }
    }

    // check if point is inside the outer boundary

    if ( inl && inr)
    for (i = 1; i < ijp1; i += ip)
    {
      z1 = z[i];
      r1 = r[i];
      z2 = z[i+ip];
      r2 = r[i+ip];
      if ( (r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) <= 0.0)
      {
        ino = 1;
        break;
      }
    }

    icheck = inl * inr * ino;
    return icheck;
  }
}


// **********************************************************************
// **********************************************************************


// compute_field_components for computing the components
// of either electrostatic fields or magnetic fields according to
// the arguments specified


int compute_field_components( double v[], double duv[],
    double amap[], double bmap[], int iflag[], char fflag[], double *sl,
    double *uq, double *vq, int iq, int jq, int il, double coef)

{
  int    imesh;
  int    jq0;
  double dl1, dl2, u0, v0, vi, ez, er, ezz, err, ezr, rqabs, rq0;
  double h, r1, r2, u1, u2, v1, v2, ez1, er1, ez2, er2, ezz1, ezz2, err1, err2,
         ezr1, ezr2, mez1, mez2, mer1, mer2, mezz1, mezz2, merr1, merr2,
         mezr1, mezr2, r1s, r2s, r1t, r2t, r12, r2s1s;

  // set mapping coefficients a and b

  set_mapping_coefficients_for_one_element( amap, bmap, iq, jq, il);

  // set sl = minimum mesh length

  dl1     = 2.0*sqrt(map.a1*map.a1 + map.b1*map.b1);
  dl2     = 2.0*sqrt(map.a2*map.a2 + map.b2*map.b2);
  *sl  = ( dl1 < dl2) ? dl1 : dl2;

  // transfer coordinates (z and r) in physical space to (u and v)
  // on mapping plane

  transfer_z_and_r_to_u_and_v( &u0, &v0);
  *uq = u0;
  *vq = v0;

  // if point (zq, rq) is outside element (iq, jq), set imesh = 0

  if ( fabs(u0) > 1.0001 || fabs(v0) > 1.0001)  imesh = 0;

  // if point (zq, rq) is inside element (iq, jq),
  //  compute field and set itest = 1

  else

  {
    if ( fflag[(jq-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
       ( duv, v, amap, bmap, iflag, fflag, iq, jq, il);

    compute_potential_and_field( &vi, &ez, &er, &ezz, &err, &ezr,
        v, amap, bmap, duv, u0, v0, coef, iq, jq, il);

    if ( coef == 1.0)
    {
      ele.vi  = vi;
      ele.ez  = ez;
      ele.er  = er;
      ele.ezz = ezz;
      ele.err = err;
      ele.ezr = ezr;
    }
    else
    {
      mag.vi  = vi;
      if ( mag.ksv == 1)
      {
        mag.ez  = ez;
        mag.er  = er;
        mag.ezz = ezz;
        mag.err = err;
        mag.ezr = ezr;
      }
      else
      {
        rqabs = fabs(ray.rq);
   
        if ( iq == mag.il)
        {
          rq0 = ray.rq;

          h   = mag.r[(jq+jq-2)*mag.ip+iq+iq-1];
          r1  = 0.01*h;

          if ( rqabs < r1)
          {
            ray.rq = r1;
            transfer_z_and_r_to_u_and_v( &u1, &v1);
            jq0 = jq;
            if ( u1 > 1.0001)
            {
              jq0 = jq + 1;
              set_mapping_coefficients_for_one_element( amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v( &u1, &v1);
              if ( fflag[(jq0-1)*il+iq] == '0')
                set_potential_derivatives_to_u_v
                  ( duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            if ( u1 < -1.0001)
            {
              jq0 = jq - 1;
              set_mapping_coefficients_for_one_element( amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v( &u1, &v1);
              if ( fflag[(jq0-1)*il+iq] == '0')
                set_potential_derivatives_to_u_v
                  ( duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            compute_potential_and_field( &vi, &ez1, &er1, &ezz1, &err1, &ezr1,
              v, amap, bmap, duv, u1, v1, coef, iq, jq0, il);

            r2     = 2.0*r1;
            ray.rq = r2;
            transfer_z_and_r_to_u_and_v( &u2, &v2);
            jq0 = jq;
            if ( u2 > 1.0001)
            {
              jq0 = jq + 1;
              set_mapping_coefficients_for_one_element( amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v( &u2, &v2);
              if ( fflag[(jq0-1)*il+iq] == '0')
                set_potential_derivatives_to_u_v
                  ( duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            if ( u2 < -1.0001)
            {
              jq0 = jq - 1;
              set_mapping_coefficients_for_one_element( amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v( &u2, &v2);
              if ( fflag[(jq0-1)*il+iq] == '0')
                set_potential_derivatives_to_u_v
                  ( duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            compute_potential_and_field( &vi, &ez2, &er2, &ezz2, &err2, &ezr2,
              v, amap, bmap, duv, u2, v2, coef, iq, jq0, il);

            mez1  = er1/(coef*r1);
            mer1  = -ez1/(coef*r1);
            mez2  = er2/(coef*r2);
            mer2  = -ez2/(coef*r2);
            mezz1 = ezr1/(coef*r1);
            mezz2 = ezr2/(coef*r2);
            merr1 = -(ezr1-ez1/r1)/(coef*r1);
            merr2 = -(ezr2-ez2/r2)/(coef*r2);
            mezr1 = -ezz1/(coef*r1);
            mezr2 = -ezz2/(coef*r2);

            r1s   = r1*r1;
            r2s   = r2*r2;
            r1t   = r1*r1s;
            r2t   = r2*r2s;
            r12   = r1*r2;
            r2s1s = r2s - r1s;

            ray.rq = rq0;
            mag.ez  = (mez1*r2s-mez2*r1s)/r2s1s - (mez1-mez2)*rq0*rq0/r2s1s;
            mag.er  = (-(mer2*r1t-mer1*r2t)
                    + (mer2*r1-mer1*r2)*rq0*rq0)*rqabs/(r12*r2s1s);
            mag.ezz = (mezz1*r2s-mezz2*r1s)/r2s1s - (mezz1-mezz2)*rq0*rq0/r2s1s;
            mag.err = (merr1*r2s-merr2*r1s)/r2s1s - (merr1-merr2)*rq0*rq0/r2s1s;
            mag.ezr = (-(mezr2*r1t-mezr1*r2t)+(mezr2*r1-mezr1*r2)*rq0*rq0)*rqabs
                    / (r12*r2s1s);
          }
          else
          {
            mag.ez  = er/(coef*rqabs);
            mag.er  = -ez/(coef*rqabs);
            mag.ezz = ezr/(coef*rqabs);
            mag.err = -(ezr-ez/rqabs)/(coef*rqabs);
            mag.ezr = -ezz/(coef*rqabs);
          }
        }
        else
        {
          mag.ez  = er/(coef*rqabs);
          mag.er  = -ez/(coef*rqabs);
          mag.ezz = ezr/(coef*rqabs);
          mag.err = -(ezr-ez/rqabs)/(coef*rqabs);
          mag.ezr = -ezz/(coef*rqabs);
        }
      }
    }

    imesh = 1;
  }

  return imesh;
}


// **********************************************************************
// **********************************************************************


// transfer_z_and_r_to_u_and_v for transferring coordinates (z, r)
// in phisical space to (u, v) on mapping plane


void transfer_z_and_r_to_u_and_v( double *uq, double *vq)

{
  double za0, rb0, c0, z, r, u0, v0, u, v, dz, dr, fz, fr, gz, gr, cj;
  int    n;

  // initialise u0 and v0

  za0 = ray.zq - map.a0;
  rb0 = ray.rq - map.b0;
  c0  = map.a1*map.b2 - map.a2*map.b1;
  u0  = (map.b2*za0 - map.a2*rb0)/c0;
  v0  = (map.a1*rb0 - map.b1*za0)/c0;

  // find u and v using newton's iteration method

  n = 0;
  do
  {
    z = map.a0+(map.a1+map.a3*v0+(map.a4+map.a6*v0)*u0)*u0
      + (map.a2+(map.a5+(map.a7+map.a8*u0)*u0)*v0)*v0;
    r = map.b0+(map.b1+map.b3*v0+(map.b4+map.b6*v0)*u0)*u0
      + (map.b2+(map.b5+(map.b7+map.b8*u0)*u0)*v0)*v0;

    dz = z - ray.zq;
    dr = r - ray.rq;

    fz = map.b2 + (map.b3+map.b6*u0)*u0
       + 2.*(map.b5+(map.b7+map.b8*u0)*u0)*v0;
    fr = map.a2 + (map.a3+map.a6*u0)*u0
       + 2.*(map.a5+(map.a7+map.a8*u0)*u0)*v0;
    gz = map.b1 + (map.b3+map.b7*v0)*v0
       + 2.*(map.b4+(map.b6+map.b8*v0)*v0)*u0;
    gr = map.a1 + (map.a3+map.a7*v0)*v0
       + 2.*(map.a4+(map.a6+map.a8*v0)*v0)*u0;

    cj = fz*gr - fr*gz;
    if ( cj == 0.0)  break;
    fz = fz/cj;
    fr = -fr/cj;
    gz = -gz/cj;
    gr = gr/cj;

    u = u0 - (fz*dz+fr*dr);
    v = v0 - (gz*dz+gr*dr);

    if ( fabs(u-u0) < 1.e-5 && fabs(v-v0) < 1.e-5) break;
    if ( ++n > 500) break;

    u0 = u;
    v0 = v;
  } while ( 1);

  *uq = u;
  *vq = v;
}


// **********************************************************************
// **********************************************************************


// set_potential_derivatives_to_u_v for setting derivatives of potential
// to u and v at the nodes of element (iq, jq)


void set_potential_derivatives_to_u_v
     ( double duv[], double v[], double amap[], double bmap[],
       int iflag[], char fflag[], int iq, int jq, int il)

{
  int    ip, k, l, m, kk;
  int    lo0, lo1, lo2, lo3, lo4;
  double uvc[9], uvv[9], uvm[5];

  // set some constants

  ip = il + il + 1;
  k  = (jq-1)*il + iq;
  kk = 2*(jq-1)*ip + iq + iq - 1;
  l  = 16 * (k-1);
  fflag[k] = '1';

  // if this element is not the electrode (i.e. ieie[k] < 10),
  // compute the derivatives

  if ( iflag[k] < 10)
  {
    // set some logical parameters

    lo0 = ( iq == il) ? 1 : 0;
    lo1 = ( iflag[k] == 1 || iflag[k] == 4 || iflag[k] == 7) ? 1 : 0;
    lo2 = ( iflag[k] == 2 || iflag[k] == 5 || iflag[k] == 8) ? 1 : 0;
    lo3 = ( iflag[k] == 3 || iflag[k] == 4 || iflag[k] == 5) ? 1 : 0;
    lo4 = ( iflag[k] == 6 || iflag[k] == 7 || iflag[k] == 8) ? 1 : 0;

    // compute the cross term derivatives at 8 nodes of the element
    // using bi-quadratic potential function

    compute_cross_term_derivatives( uvc, v, kk, il);

    // compute the derivatives at 4 vertices of the element

    compute_derivatives_at_vertices
      ( uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4);

    // compute the derivatives at 4 middle nodes of the element

    compute_derivatives_at_middle_nodes
      ( uvm, uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4);

    // store the derivatives in array duv

    for (m = 1; m <= 8; ++m) duv[l+m]    = uvv[m];
    for (m = 1; m <= 4; ++m) duv[l+m+8]  = uvm[m];
    for (m = 1; m <= 4; ++m) duv[l+m+12] = uvc[m];
  }
}


// **********************************************************************
// **********************************************************************


// compute_cross_term_derivatives for computing the cross term
// derivatives at 8 nodes of element (iq, jq)


void compute_cross_term_derivatives( double uvc[], double v[], int k, int il)

{

  int    m, n, ip;
  double v1, v2, v3, v4, v5, v6, v7, v8, v9;

  // set integers m and n

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  // set potential values at 9 nodes

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v5 = v[m+1];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  // compute the cross term derivatives

  uvc[1] = - 2.25*v1 + 3.0*v2 - 0.75*v3 + 3.0*v4 - 4.0*v5 +     v6
           - 0.75*v7 +     v8 - 0.25*v9;
  uvc[2] =   0.75*v1 - 3.0*v2 + 2.25*v3 -     v4 + 4.0*v5 - 3.0*v6
           + 0.25*v7 -     v8 + 0.75*v9;
  uvc[3] =   0.75*v1 -     v2 + 0.25*v3 - 3.0*v4 + 4.0*v5 -     v6
           + 2.25*v7 - 3.0*v8 + 0.75*v9;
  uvc[4] = - 0.25*v1 +     v2 - 0.75*v3 +     v4 - 4.0*v5 + 3.0*v6
         - 0.75*v7 + 3.0*v8 - 2.25*v9;
  uvc[5] =  0.75*(v3-v1) - v6 + v4 + 0.25*(v9-v7);
  uvc[6] = -0.25*(v3-v9) + v2 - v8 - 0.75*(v1-v7);
  uvc[7] = -0.25*(v3-v1) + v6 - v4 - 0.75*(v9-v7);
  uvc[8] =  0.75*(v3-v9) - v2 + v8 + 0.25*(v1-v7);
}


// **********************************************************************
// **********************************************************************


// compute_derivatives_at_vertices for computing the
// derivatives at 4 vertices of element (iq, jq)


void compute_derivatives_at_vertices( double uvv[], double uvc[],
     double v[], double amap[], double bmap[], int k, int iq, int jq,
     int il, int lo0, int lo1, int lo2, int lo3, int lo4)

{
  int    l, m, n, ip;
  double s[65], a[26], ai1[26], ai2[26], ai3[26], ai4[26], p[26]; 
  double t1b, t2b, t1d, t2d, t1, t2, t3, pai0,
         v1, v2, v3, v4, v6, v7, v8, v9;

  // initialise array s to zero

  for (l = 1; l <= 64; ++l) s[l] = 0.0; 

  t1b  = 0.0;
  t2b  = 0.0;
  t1d  = 0.0;
  t2d  = 0.0;

  // set integers m and n

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  // set potential values at 9 nodes

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  // set the inverse matrices ai1 - ai4

  set_mapping_coefficients_for_one_element( amap, bmap, iq, jq, il);

  set_derivatives_of_z_r_to_u_v( a, -1.0,  1.0);
  set_elements_of_inverse_array( ai1, a);

  set_derivatives_of_z_r_to_u_v( a, -1.0, -1.0);
  set_elements_of_inverse_array( ai2, a);

  set_derivatives_of_z_r_to_u_v( a,  1.0,  1.0);
  set_elements_of_inverse_array( ai3, a);

  set_derivatives_of_z_r_to_u_v( a,  1.0, -1.0);
  set_elements_of_inverse_array( ai4, a);

  // set the matrix coefficients s and uvv

  // set the coefficients on the first and third lines of the matrix

  if ( lo1)
  {
    if ( lo2)
    {
      s[1]   = 1.0;
      uvv[1] = 0.5*(v7-v1);
      s[19]  = 1.0;
      uvv[3] = 0.5*(v9-v3);
    }
    else
    {
      s[1]   = 1.0;
      s[5]   = -1.0;
      uvv[1] = -2.0*(v1-v4-v4+v7);
      s[19]  = 1.0;
      s[23]  = -1.0;
      uvv[3] = -2.0*(v3-v6-v6+v9);
    }
  }
  else
  {
    m = k - ip;
    n = m - ip;
    set_mapping_coefficients_for_one_element( amap, bmap, iq, jq-1, il);

    set_derivatives_of_z_r_to_u_v( a,  1.0,  1.0);
    multiply_matrices_a_and_ai( a, ai1, p);

    t1     = -5.5*v1   + 8.0*v4   - 2.5*v7;
    t2     = -2.5*v3   + 8.0*v2   - 5.5*v1;
    t3     = -0.5*v[n] + 4.0*v[m] - 3.5*v[k];

    s[1]   = 3.0*p[1] - p[3] + 4.0*p[13];
    s[2]   = 3.0*p[6] - p[8] - 4.0*p[18];
    s[4]   = p[18];
    s[5]   = -p[13];
    uvv[1] = p[23]*uvc[1] + p[13]*t1 + p[18]*t2 - t3;

    set_derivatives_of_z_r_to_u_v( a,  1.0, -1.0);
    multiply_matrices_a_and_ai( a, ai2, p);

    t1 = -5.5*v3     + 8.0*v6    - 2.5*v9;
    t2 = -5.5*v3     + 8.0*v2    - 2.5*v1;
    t3 = -0.5*v[n+2] + 4.*v[m+2] - 3.5*v[k+2];

    if ( lo0)
    {
      pai0   = p[23] / ai2[25];
      s[18]  = -p[18] + pai0*ai2[20];
      s[19]  = 3.0*p[1] - p[3] + 4.0*p[13] + pai0*(ai2[5] -4.0*ai2[15]);
      s[20]  = 3.0*p[6] - p[8] + 4.0*p[18] + pai0*(ai2[10]-4.0*ai2[20]);
      s[23]  = -p[13] + pai0*ai2[15];
      uvv[3] = (p[13]-pai0*ai2[15])*t1 + (p[18]-pai0*ai2[20]) - t3;
      t1b    = t1;
      t2b    = t2;
    }
    else
    {
      s[18]  = -p[18];
      s[19]  = 3.0*p[1] - p[3] + 4.0*p[13];
      s[20]  = 3.0*p[6] - p[8] + 4.0*p[18];
      s[23]  = -p[13];
      uvv[3] = p[23]*uvc[2] + p[13]*t1 + p[18]*t2 - t3;
    }
  }

  // set coefficients on the fifth and seventh lines of the matrix

  if ( lo2)
  {
    if ( lo1)
    {
      s[37]  = 1.0;
      uvv[5] = 0.5*(v7-v1);
      s[55]  = 1.0;
      uvv[7] = 0.5*(v9-v3);
    }
    else
    {
      s[33]  = -1.0;
      s[37]  = 1.0;
      uvv[5] = 2.0*(v1-v4-v4+v7);
      s[51]  = -1.0;
      s[55]  = 1.0;
      uvv[7] = 2.0*(v3-v6-v6+v9);
    }
  }
  else
  {
    l = k + ip + ip;
    m = l + ip;
    n = m + ip;
    set_mapping_coefficients_for_one_element( amap, bmap, iq, jq+1, il);

    set_derivatives_of_z_r_to_u_v( a, -1.0,  1.0);
    multiply_matrices_a_and_ai( a, ai3, p);

    t1     = -2.5*v1   + 8.0*v4   - 5.5*v7;
    t2     = -2.5*v9   + 8.0*v8   - 5.5*v7;
    t3     = -3.5*v[l] + 4.0*v[m] - 0.5*v[n];

    s[33]  = p[13];
    s[37]  = -(3.0*p[1] + p[3] + 4.0*p[13]);
    s[38]  = -(3.0*p[6] + p[8] + 4.0*p[18]);
    s[40]  = p[18];
    uvv[5] = p[23]*uvc[3] + p[13]*t1 + p[18]*t2 - t3;

    set_derivatives_of_z_r_to_u_v( a, -1.0, -1.0);
    multiply_matrices_a_and_ai( a, ai4, p);

    t1 = -2.5*v3     + 8.0*v6     - 5.5*v9;
    t2 = -5.5*v9     + 8.0*v8     - 2.5*v7;
    t3 = -3.5*v[l+2] + 4.0*v[m+2] - 0.5*v[n+2];

    if ( lo0)
    {
       pai0   = p[23] / ai4[25];
       s[51]  = p[13]  - pai0*ai4[15];
       s[54]  = -p[18] + pai0*ai4[20];
       s[55]  = -3.*p[1] - p[3] - 4.0*p[13] + pai0*(ai4[5] +4.0*ai4[15]);
       s[56]  = -3.*p[6] - p[8] + 4.0*p[18] + pai0*(ai4[10]-4.0*ai4[20]);
       uvv[7] = (p[13]+pai0*ai4[15])*t1 + (p[18]-pai0*ai4[20])*t2 - t3;
       t1d    = t1;
       t2d    = t2;
    }
    else
    {
      s[51]  = p[13];
      s[54]  = -p[18];
      s[55]  = -(3.0*p[1] + p[3] + 4.0*p[13]);
      s[56]  = -(3.0*p[6] + p[8] - 4.0*p[18]);
      uvv[7] = p[23]*uvc[4] + p[13]*t1 + p[18]*t2 - t3;
    }
  }

  // set coefficients on the second and sixth lines of the matrix

  if ( lo3)
  {
    if ( lo4)
    {
      s[10]  = 1.0;
      uvv[2] = 0.5*(v1-v3);
      s[46]  = 1.0;
      uvv[6] = 0.5*(v7-v9);
    }
    else
    {
      s[10]  = 1.0;
      s[12]  = -1.0;
      uvv[2] = 2.0*(v1-v2-v2+v3);
      s[46]  = 1.0;
      s[48]  = -1.0;
      uvv[6] = 2.0*(v7-v8-v8+v9);
    }
  }
  else
  {
    n = k + ip + ip;
    set_mapping_coefficients_for_one_element( amap, bmap, iq-1, jq, il);

    set_derivatives_of_z_r_to_u_v( a, -1.0, -1.0);
    multiply_matrices_a_and_ai( a, ai1, p);

    t1     = -5.5*v1   + 8.0*v4     - 2.5*v7;
    t2     = -2.5*v3   + 8.0*v2     - 5.5*v1;
    t3     = -3.5*v[k] + 4.0*v[k-1] - 0.5*v[k-2];

    s[9]   = -(3.0*p[2] + p[4] - 4.0*p[14]);
    s[10]  = -(3.0*p[7] + p[9] + 4.0*p[19]);
    s[12]  = p[19];
    s[13]  = -p[14];
    uvv[2] = p[24]*uvc[1] + p[14]*t1 + p[19]*t2 - t3;

    set_derivatives_of_z_r_to_u_v( a,  1.0, -1.0);
    multiply_matrices_a_and_ai( a, ai3, p);

    t1     = -2.5*v1   + 8.0*v4     - 5.5*v7;
    t2     = -2.5*v9   + 8.0*v8     - 5.5*v7;
    t3     = -3.5*v[n] + 4.0*v[n-1] - 0.5*v[n-2];

    s[41]  = p[14];
    s[45]  = -(3.0*p[2] + p[4] + 4.0*p[14]);
    s[46]  = -(3.0*p[7] + p[9] + 4.0*p[19]);
    s[48]  = p[19];
    uvv[6] = p[24]*uvc[3] + p[14]*t1 + p[19]*t2 - t3;
  }

  // set coefficients on the fourth and eighth lines of the matrix

  if ( lo4)
  {
    if (lo3)
    {
      s[28]  = 1.0;
      uvv[4] = 0.5*(v1-v3);
      s[64]  = 1.0;
      uvv[8] = 0.5*(v7-v9);
    }
    else
    {
      s[26]  = -1.0;
      s[28]  = 1.0;
      uvv[4] = -2.0*(v1-v2-v2+v3);
      s[62]  = -1.0;
      s[64]  = 1.0;
      uvv[8] = -2.0*(v7-v8-v8+v9);
    }
  }
  else
  {
    if ( lo0)
    {
      s[26]  = 0.0;
      s[27]  = ai2[2];
      s[28]  = ai2[7];
      s[31]  = 0.0;
      uvv[4] = 0.0;
      s[59]  = 0.0;
      s[62]  = 0.0;
      s[63]  = ai4[2];
      s[64]  = ai4[7];
      uvv[8] = 0.0;
    }
    else
    {
      n = k + ip + ip;
      set_mapping_coefficients_for_one_element( amap, bmap, iq+1, jq, il);

      set_derivatives_of_z_r_to_u_v( a, -1.0, 1.0);
      multiply_matrices_a_and_ai( a, ai2, p);

      t1     = -5.5*v3     + 8.0*v6     - 2.5*v9;
      t2     = -5.5*v3     + 8.0*v2     - 2.5*v1;
      t3     = -0.5*v[k+4] + 4.0*v[k+3] - 3.5*v[k+2];

      s[26]  = -p[19];
      s[27]  = 3.0*p[2] - p[4] + 4.0*p[14];
      s[28]  = 3.0*p[7] - p[9] + 4.0*p[19];
      s[31]  = -p[14];
      uvv[4] = p[24]*uvc[2] + p[14]*t1 + p[19]*t2 - t3;

      set_derivatives_of_z_r_to_u_v( a,  1.0,  1.0);
      multiply_matrices_a_and_ai( a, ai4, p);

      t1     = -2.5*v3     + 8.0*v6     - 5.5*v9;
      t2     = -5.5*v9     + 8.0*v8     - 2.5*v7;
      t3     = -0.5*v[n+4] + 4.0*v[n+3] - 3.5*v[n+2];

      s[59]  = p[14];
      s[62]  = -p[19];
      s[63]  = 3.0*p[2] - p[4] - 4.0*p[14];
      s[64]  = 3.0*p[7] - p[9] + 4.0*p[19];
      uvv[8] = p[24]*uvc[4] + p[14]*t1 + p[19]*t2 - t3;
    }
  }

  // solve the full matrix equation s * x = uvv by gaussian elimination

  solve_full_matrix_equation( s, uvv, 8);

  // if this element is adjacent to axis, reset the cross term derivatives
  // uvc[2] and uvc[4]

  if ( lo0)
  {
     uvc[2] = -(ai2[ 5]*uvv[3] + ai2[10]*uvv[4] + ai2[15]*(t1b-4.0*uvv[3]
            + uvv[7]) + ai2[20]*(t2b-4.0*uvv[4]+uvv[2])) / ai2[25];
     uvc[4] = -(ai4[ 5]*uvv[7] + ai4[10]*uvv[8] + ai4[15]*(t1d-uvv[3]
            + 4.0*uvv[7]) + ai4[20]*(t2d-4.0*uvv[8]+uvv[6])) / ai4[25];
  }
}


// **********************************************************************
// **********************************************************************


// set_derivatives_of_z_r_to_u_v for setting the derivatives 
// of z and r to u and v and store them in array a


void set_derivatives_of_z_r_to_u_v( double a[], double u, double v)

{
  double zu, zv, zuu, zvv, zuv, ru, rv, ruu, rvv, ruv;

  zu  = map.a1 + map.a3*v + 2.0*map.a4*u + map.a7*v*v 
      + 2.0*(map.a6+map.a8*v)*u*v;
  zv  = map.a2 + map.a3*u + 2.0*map.a5*v + map.a6*u*u
      + 2.0*(map.a7+map.a8*u)*u*v;

  ru  = map.b1 + map.b3*v + 2.0*map.b4*u + map.b7*v*v 
      + 2.0*(map.b6+map.b8*v)*u*v;
  rv  = map.b2 + map.b3*u + 2.0*map.b5*v + map.b6*u*u
      + 2.0*(map.b7+map.b8*u)*u*v;

  zuu = 2.0*(map.a4 + (map.a6+map.a8*v)*v);
  zvv = 2.0*(map.a5 + (map.a7+map.a8*u)*u);
  zuv = map.a3 + 2.0 * (map.a6*u+map.a7*v+2.0*map.a8*u*v);

  ruu = 2.0*(map.b4 + (map.b6+map.b8*v)*v);
  rvv = 2.0*(map.b5 + (map.b7+map.b8*u)*u);
  ruv = map.b3 + 2.0 * (map.b6*u+map.b7*v+2.0*map.b8*u*v);

  a[ 1] = zu;
  a[ 2] = zv;
  a[ 3] = zuu;
  a[ 4] = zvv;
  a[ 5] = zuv;

  a[ 6] = ru;
  a[ 7] = rv;
  a[ 8] = ruu;
  a[ 9] = rvv;
  a[10] = ruv;

  a[11] = 0.0;
  a[12] = 0.0;
  a[13] = zu*zu;
  a[14] = zv*zv;
  a[15] = zu*zv;

  a[16] = 0.0;
  a[17] = 0.0;
  a[18] = ru*ru;
  a[19] = rv*rv;
  a[20] = ru*rv;

  a[21] = 0.0;
  a[22] = 0.0;
  a[23] = 2.0*zu*ru;
  a[24] = 2.0*zv*rv;
  a[25] = zu*rv + zv*ru;
}


// **********************************************************************
// **********************************************************************


// set_elements_of_inverse_array for setting the elements
// for the inverse array


void set_elements_of_inverse_array( double ai[], double a[])

{
  double c0, c1, c2, c02, uz, vz, ur, vr, uzz, vzz, urr, vrr, uzr, vzr;

  // compute the derivatives of uz, ur, uzz, urr, uzr, vz, vr, vzz, vrr, vzr

  c0  = a[1]*a[7] - a[2]*a[6];
  c1  = a[3]*a[7] + a[1]*a[10] - a[5]*a[6] - a[2]*a[8];
  c2  = a[5]*a[7] + a[1]*a[9]  - a[4]*a[6] - a[2]*a[10];
  c02 = c0 * c0;

  uz  =  a[7] / c0;
  vz  = -a[6] / c0;
  ur  = -a[2] / c0;
  vr  =  a[1] / c0;

  uzz =  (a[10]*c0-a[7]*c1)/c02*uz + (a[9] *c0-a[7]*c2)/c02*vz;
  vzz = -(a[8] *c0-a[6]*c1)/c02*uz - (a[10]*c0-a[6]*c2)/c02*vz;
  urr = -(a[5] *c0-a[2]*c1)/c02*ur - (a[4] *c0-a[2]*c2)/c02*vr;
  vrr =  (a[3] *c0-a[1]*c1)/c02*ur + (a[5] *c0-a[1]*c2)/c02*vr;
  uzr =  (a[10]*c0-a[7]*c1)/c02*ur + (a[9] *c0-a[7]*c2)/c02*vr;
  vzr = -(a[8] *c0-a[6]*c1)/c02*ur - (a[10]*c0-a[6]*c2)/c02*vr;

  // store these value in array ai

  ai[ 1] = uz;
  ai[ 2] = ur;
  ai[ 3] = uzz;
  ai[ 4] = urr;
  ai[ 5] = uzr;

  ai[ 6] = vz;
  ai[ 7] = vr;
  ai[ 8] = vzz;
  ai[ 9] = vrr;
  ai[10] = vzr;

  ai[11] = 0.0;
  ai[12] = 0.0;
  ai[13] = uz*uz;
  ai[14] = ur*ur;
  ai[15] = uz*ur;

  ai[16] = 0.0;
  ai[17] = 0.0;
  ai[18] = vz*vz;
  ai[19] = vr*vr;
  ai[20] = vz*vr;

  ai[21] = 0.0;
  ai[22] = 0.0;
  ai[23] = 2.0*uz*vz;
  ai[24] = 2.0*ur*vr;
  ai[25] = uz*vr + ur*vz;
}


// **********************************************************************
// **********************************************************************


// multiply_matrices_a_and_ai for multiplying matrix a and matrix ai
// and store in array p


void multiply_matrices_a_and_ai( double a[], double ai[], double p[])

{
  int    i, j, k, l, m, n;
  double sum;

  for (i = 1; i <= 5; ++i)
  {
    for (j = 1; j <= 5; ++j)
    {
      sum = 0.0;
      for (k = 1; k <= 5; ++k)
      {
        l = (k-1)*5 + i;
        m = (j-1)*5 + k;
        sum += a[l] * ai[m];
      }
      n = (j-1)*5+i;
      p[n] = sum;
    }
  }
}


// **********************************************************************
// **********************************************************************


// solve_full_matrix_equation for solving the full matrix equation
// using the gaussian elimination and backward substitution method


void solve_full_matrix_equation( double a[], double b[], int ll)

{
  int    l0, l2, ia, i1, i2, la, lb, lc, ma, i, k, l, n;
  double x, y;

  // set various constants

  l0 = ll - 1;
  l2 = ll * ll;

  // step 1 - gaussian elimination

  ia = -ll;

  for (l = 1; l <= l0; ++l)
  {
    ia += ll;
    i1 = ia + l;
    i2 = ia + ll;
    x  = a[i1];
    if ( x == 0.0) error_message( "diagonal element of matrix is zero ");

    for (i = i1; i <= i2; ++i) a[i] = a[i] / x;

    b[l] = b[l]/x;
    la   = l+1;
    ma   = (l-1)*ll;

    for (k = la; k <= ll; ++k)
    {
      ma += ll;
      y  = a[ma+l];
      for (n = l; n <= ll; ++n) a[n+ma] -= y * a[ia+n];
      b[k] = b[k] - y*b[l];
    }
  }

  // step 2 - backward substitution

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

    // reset appropriate element of b to store the solutions

    b[la] = x;
  }
}


// **********************************************************************
// **********************************************************************


// compute_derivatives_at_middle_nodes for computing the
// derivatives at 4 middle nodes of element (iq, jq)


void compute_derivatives_at_middle_nodes
     ( double uvm[], double uvv[], double uvc[], double v[],
       double amap[], double bmap[], int k, int iq, int jq,
       int il, int lo0, int lo1, int lo2, int lo3, int lo4)

{
  int    m, n, l, ip;
  double a[26], ai1[26], ai2[26], ai3[26], ai4[26], p[26];
  double v1, v2, v3, v4, v5, v6, v7, v8, v9, a1, b1, c1, a2, b2, c2;
  double vvl, vvr, vuu, vud, t;

  // set integers m and n

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  // set potential values at 9 nodes

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v5 = v[m+1];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  // set the inverse matrices ai1 - ai4

  set_mapping_coefficients_for_one_element( amap, bmap, iq, jq, il);

  set_derivatives_of_z_r_to_u_v( a, -1.0,  0.0);
  set_elements_of_inverse_array( ai1, a);

  set_derivatives_of_z_r_to_u_v( a,  0.0,  1.0);
  set_elements_of_inverse_array( ai2, a);

  set_derivatives_of_z_r_to_u_v( a,  1.0,  0.0);
  set_elements_of_inverse_array( ai3, a);

  set_derivatives_of_z_r_to_u_v( a,  0.0, -1.0);
  set_elements_of_inverse_array( ai4, a);

  // set derivatives at 2 mid-nodes along the left and right edges

  if ( lo1)
  {
    a1 = 1.0;
    b1 = -1.0;
    c1 = -2.0*(v2-v5-v5+v8);
  }
  else
  {
    m = k - ip;
    n = m - ip;
    vvl = 0.75*(v1-v3) - 0.25*(uvv[2]+uvv[4]);

    set_mapping_coefficients_for_one_element( amap, bmap, iq, jq-1, il);

    set_derivatives_of_z_r_to_u_v( a, 1.0,  0.0);
    multiply_matrices_a_and_ai( a, ai1, p);

    a1 = 3.0*p[1] - p[3] + 4.0*p[13];
    b1 = -p[13];
    c1 = (p[8]-3.0*p[6])*vvl - p[13]*(5.5*v2-8.0*v5+2.5*v8)
       + 2.0*p[18]*(v3-v2-v2+v1+0.25*(uvv[4]-uvv[2]))
       + p[23]*uvc[5] + 0.5*v[n+1] - 4.*v[m+1] + 3.5*v[k+1];
  }

  if ( lo2)
  {
    a2 = -1.0;
    b2 = 1.0;
    c2 = 2.0*(v2-v5-v5+v8);
  }
  else
  {
    l   = k + ip + ip;
    m   = l + ip;
    n   = m + ip;
    vvr = 0.75*(v7-v9) - 0.25*(uvv[6]+uvv[8]);

    set_mapping_coefficients_for_one_element( amap, bmap, iq, jq+1, il);

    set_derivatives_of_z_r_to_u_v( a, -1.0,  0.0);
    multiply_matrices_a_and_ai( a, ai3, p);

    a2 = p[13];
    b2 = -(3.0*p[1] + p[3] + 4.*p[13]);
    c2 = (p[8]+3.0*p[6])*vvr - p[13]*(2.5*v2-8.0*v5+5.5*v8)
       + 2.0*p[18]*(v9-v8-v8+v7+0.25*(uvv[8]-uvv[6]))
       + p[23]*uvc[7] + 3.5*v[l+1] - 4.0*v[m+1] + 0.5*v[n+1];
  }

  if ( lo1 && lo2)
  {
    uvm[1] = 0.5*(v8 - v2);
    uvm[3] = uvm[1];
  }
  else
  {
    t      = a2*b1 - a1*b2;
    uvm[1] =  (c2*b1-c1*b2)/t;
    uvm[3] = -(c2*a1-c1*a2)/t;
  }

  // set derivatives at 2 mid-nodes along the upper and lower edges

  if ( lo3) 
  {
    a1 = 1.0;
    b1 = -1.0;
    c1 = 2.0*(v4-v5-v5+v6);
  }
  else
  {
    m = k + ip;
    vuu = 0.75*(v7-v1) - 0.25*(uvv[1]+uvv[5]);

    set_mapping_coefficients_for_one_element( amap, bmap, iq-1, jq, il);
    set_derivatives_of_z_r_to_u_v( a,  0.0, -1.0);
    multiply_matrices_a_and_ai( a, ai2, p);

    a1 = -(3.0*p[7] + p[9] + 4.0*p[19]);
    b1 = p[19];
    c1 = (p[4]+3.*p[2])*vuu
       + 2.0*p[14]*(v1-v4-v4+v7+0.25*(uvv[1]-uvv[5]))
       - p[19]*(2.5*v6-8.*v5+5.5*v4)
       + p[24]*uvc[6] + 3.5*v[m] - 4.*v[m-1] + 0.5*v[m-2];
  }

  if ( lo4)
  {
    a2 = -1.0;
    b2 = 1.0;
    c2 = -2.0*(v4-v5-v5+v6);
  }
  else
  {
    m = k + ip;
    if ( lo0)
    {
      a2 = 0.0;
      b2 = ai4[7];
      c2 = -ai4[2]*(-0.75*v3+0.75*v9-0.25*uvv[3]-0.25*uvv[7]);
    }
    else
    {
      vud = 0.75*(v9-v3) - 0.25*(uvv[3]+uvv[7]);

      set_mapping_coefficients_for_one_element( amap, bmap, iq+1, jq, il);

      set_derivatives_of_z_r_to_u_v( a,  0.0,  1.0);
      multiply_matrices_a_and_ai( a, ai4, p);

      a2 = -p[19];
      b2 = 3.0*p[7] - p[9] + 4.0*p[19];
      c2 = (p[4]-3.0*p[2])*vud
         + 2.0*p[14]*(v3-v6-v6+v9+0.25*(uvv[3]-uvv[7]))
         - p[19]*(5.5*v6-8.*v5+2.5*v4)
         + p[24]*uvc[8] + 3.5*v[m+2] - 4.0*v[m+3] + 0.5*v[m+4];
    }
  }

  if ( lo3 && lo4)
  {
    uvm[2] = 0.5*(v4 - v6);
    uvm[4] = uvm[2];
  }
  else
  {
    t = a2*b1 - a1*b2;
    uvm[2] =  (c2*b1-c1*b2)/t;
    uvm[4] = -(c2*a1-c1*a2)/t;
  }
}


// **********************************************************************
// **********************************************************************


// compute_potential_and_field for computing the accelerating terms
// from the potentials and derivatives at vertices of element


void compute_potential_and_field( double *vi, double *ez,
     double *er, double *ezz, double *err, double *ezr,
     double v[], double amap[], double bmap[], double duv[],
     double uq, double vq, double coef, int iq, int jq, int il)
       
{
  int    ii, jj, ip, k, k1, k2, l;
  double ceta, vux, vvx, vuux, vvvx, vuvx;
  double vx[26], a[26], ai[26], anu[6], anv[6], anu1[6], anv1[6],
         anu2[6], anv2[6];

  // set some variables

  ceta = coef * param.eta;

  ii = iq + iq - 1;
  jj = jq + jq - 2;
  ip = il + il + 1;
  k  = jj*ip + ii;
  k1 = k + ip;
  k2 = k1 + ip;
  l  = 16*((jq-1)*il + iq - 1);

  // set array vx with approriate potentials and derivatives in one element

  vx[1]  = v[k+2];
  vx[2]  = v[k+1];
  vx[3]  = v[k];
  vx[4]  = duv[l+4];
  vx[5]  = duv[l+2];

  vx[6]  = v[k1+2];
  vx[7]  = v[k1+1];
  vx[8]  = v[k1];
  vx[9]  = duv[l+12];
  vx[10] = duv[l+10];

  vx[11] = v[k2+2];
  vx[12] = v[k2+1];
  vx[13] = v[k2];
  vx[14] = duv[l+8];
  vx[15] = duv[l+6];

  vx[16] = duv[l+3];
  vx[17] = duv[l+9];
  vx[18] = duv[l+1];
  vx[19] = duv[l+14];
  vx[20] = duv[l+13];

  vx[21] = duv[l+7];
  vx[22] = duv[l+11];
  vx[23] = duv[l+5];
  vx[24] = duv[l+16];
  vx[25] = duv[l+15];

  // for electrostatic field if jq == 1, set vx[4] = vx[5] = 0

  if ( coef == 1.0 && jq == 1)
  {
    vx[4] = 0.0;
    vx[5] = 0.0;
  }

  // set anu and anv for the shape functions

  set_shape_function_and_derivatives( anu, anu1, anu2, uq);
  set_shape_function_and_derivatives( anv, anv1, anv2, vq);

  // compute potential and derivatives vi, vux, vvx, vuux, vvvx and vuvx
  // from the shape functions

  *vi  = compute_potential_derivatives( anu,   anv, vx);
  vux  = compute_potential_derivatives( anu1,  anv, vx);
  vvx  = compute_potential_derivatives( anu,  anv1, vx);
  vuux = compute_potential_derivatives( anu2,  anv, vx);
  vvvx = compute_potential_derivatives( anu,  anv2, vx);
  vuvx = compute_potential_derivatives( anu1, anv1, vx);

  /* compute the actual field components ez, er, ezz, err and ezr */

  set_mapping_coefficients_for_one_element( amap, bmap, iq, jq, il);
  set_derivatives_of_z_r_to_u_v( a, uq, vq);
  set_elements_of_inverse_array( ai, a);

  *ez  = ceta*(vux*ai[1]+vvx*ai[6]); 
  *er  = ceta*(vux*ai[2]+vvx*ai[7]);
  *ezz = ceta*(vux*ai[ 3]+vvx*ai[ 8]+vuux*ai[13]+vvvx*ai[18]+vuvx*ai[23]);
  *err = ceta*(vux*ai[ 4]+vvx*ai[ 9]+vuux*ai[14]+vvvx*ai[19]+vuvx*ai[24]);
  *ezr = ceta*(vux*ai[ 5]+vvx*ai[10]+vuux*ai[15]+vvvx*ai[20]+vuvx*ai[25]);
}


// **********************************************************************
// **********************************************************************


// set_shape_function_and_derivatives for setting the shape function
// and the first and second derivatives


void set_shape_function_and_derivatives
     ( double an[], double an1[], double an2[], double x)

{
  double x2, x3, x4;

  x2 = x * x;
  x3 = x2 * x;
  x4 = x2 * x2;

  an[1]  =       -0.75*x +     x2 + 0.25*x3 - 0.5*x4;
  an[2]  =  1.0          - 2.0*x2           +     x4;
  an[3]  =        0.75*x +     x2 - 0.25*x3 - 0.5*x4;
  an[4]  = -0.25*(x-x2-x3+x4);
  an[5]  = -0.25*(x+x2-x3-x4);

  an1[1] = -0.75 + 2.0*x + 0.75*x2 - 2.0*x3;
  an1[2] = -4.0*(x-x3);
  an1[3] =  0.75 + 2.0*x - 0.75*x2 - 2.0*x3;
  an1[4] = -0.25*(1.0-2.0*x-3.0*x2+4.0*x3);
  an1[5] = -0.25*(1.0+2.0*x-3.0*x2-4.0*x3);

  an2[1] =  2.0 + 1.5*x - 6.0*x2;
  an2[2] = -4.0*( 1.0 - 3.0*x2);
  an2[3] =  2.0 - 1.5*x - 6.0*x2;
  an2[4] = -0.5*(-1.0-3.0*x+6.0*x2);
  an2[5] = -0.5*( 1.0-3.0*x-6.0*x2);
}


// **********************************************************************
// **********************************************************************


// compute_potential_derivatives for setting potential or derivatives
// from the shape functions


double compute_potential_derivatives( double au[], double av[], double vx[])

{
  double sum;
  int    i, j, k;

  sum = 0.0;
  k   = 0;

  for (i = 1; i <= 5; ++i)
  for (j = 1; j <= 5; ++j)
  sum += au[i]*av[j]*vx[++k];

  return sum;
}


// **********************************************************************
// **********************************************************************


// set_crossing_point for setting the coordinates of crossing point
// between the trajectory and the mid-plane of element


void  set_crossing_point( double ren[])

{
  int    i, j, kq;
  double xcr, ycr, zqcr, rqcr;

  // calculate the intersection coordinate (xcr, ycr)

  kq = (2*ele.jq-1)*ele.ip + ele.iq + ele.iq - 1;

  set_intersection_coordinates_between_two_lines( &xcr, &ycr, ray.zq0, ray.rq0,
    ray.zq, ray.rq, ele.z[kq], ele.r[kq], ele.z[kq+2], ele.r[kq+2]);

  ele.zcr[ele.jq] = xcr;
  ele.rcr[ele.jq] = ycr;
  ele.scr[ele.jq] = arctan2( ray.rq-ray.rq0, ray.zq-ray.zq0);
  ele.icr[ele.jq] = ele.iq;

  // set ren = the envelope of the trajectory

  if (ycr > ren[ele.jq]) ren[ele.jq] = ycr;

  // if there are elements between this intersection point
  // and the previous intersection point, set coordinates
  // in the elements between

  if ( ele.jq > ele.jq0+1)
  for (j = ele.jq0+1; j < ele.jq; ++j)
  {
    i = ele.iq;
    do
    {
      kq = (2*j-1)*ele.ip + i + i - 1;
      set_intersection_coordinates_between_two_lines( &xcr, &ycr, ray.zq, ray.rq,
        ele.zcr[ele.jq0], ele.rcr[ele.jq0], ele.z[kq], ele.r[kq],
        ele.z[kq+2], ele.r[kq+2]);

      if ( ycr >= ele.r[kq+2] && ycr <= ele.r[kq])  break;
      else
      {
        if ( ycr < ele.r[kq+2])  ++i;
        if ( ycr > ele.r[kq])    --i;
      }
    }
    while (1);

    ele.zcr[j] = xcr;
    ele.rcr[j] = ycr;
    zqcr = ray.zq-ele.zcr[ele.jq0];
    rqcr = ray.rq-ele.rcr[ele.jq0];
    ele.scr[j] = arctan2( rqcr, zqcr);
    ele.icr[j] = i;

    if ( ren[j] < ycr)  ren[j] = ycr;
  }

  ele.jq0 = ele.jq;
}


// **********************************************************************
// **********************************************************************


void compute_magnetic_field_components( int *ihitm)

{
  int    icheckm, imeshm, fl;
  int    nm = 0, i1, i2, j1, j2, i, j, k;
  double dz, bax, bax1, bax2, bax3, r2;

  // compute magnetic flux density from the axial fields

  if ( mag.iaxb)
  {
    // search mesh point j, which makes zq between mag.z[j] and mag.z[j+1]

    for (j = 1; j < ele.jp; ++j)
      if ( ray.zq >= mag.zax[j] && ray.zq <= mag.zax[j+1]) break;

    // set the axial flux density and its derivatives at zq

    dz   = (ray.zq - mag.zax[j])/(mag.zax[j+1] - mag.zax[j]);
    bax  = mag.b[j]  + (mag.b[j+1]-mag.b[j])*dz;
    bax1 = mag.b1[j] + (mag.b1[j+1]-mag.b1[j])*dz;
    bax2 = mag.b2[j] + (mag.b2[j+1]-mag.b2[j])*dz;
    bax3 = mag.b3[j] + (mag.b3[j+1]-mag.b3[j])*dz;

    // compute magnetic field components

    r2      = ray.rq * ray.rq;
    mag.ez  = param.eta*(bax - 0.25*bax2*r2);
    mag.er  = param.eta*(-0.5*bax1 + 0.0625*bax3*r2)*ray.rq;
    mag.ezz = param.eta*(bax1 - 0.25*bax3*r2*ray.rq);
    mag.err = param.eta*(-0.5*bax1 + 3.0*bax3*r2/16.0);
    mag.ezr = -param.eta*0.5*bax2*ray.rq;
  }

  // compute magnetic flux density from the magnetic potentials in space

  else

  {
    // check if point (zq, rq) is inside magnetic lens mesh

    icheckm = check_point_inside_mesh( mag.z, mag.r, mag.ip, mag.jp, &fl);

    if ( icheckm != 1)  // point is outside magnetic lens region
    {
      mag.ez   = 0.0;
      mag.er   = 0.0;
      mag.ezz  = 0.0;
      mag.err  = 0.0;
      mag.ezr  = 0.0;
      mag.imag = ( ray.zq < mag.z[1] && fabs(ray.rq) < mag.r[1]) ? -1 : 0;
    }
    else                // point is inside magnetic lens region
    {
      do
      {
        mag.imag = 1;
        imeshm = compute_field_components
                 ( mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                   &mag.sl, &mag.uq, &mag.vq, mag.iq, mag.jq, mag.il, constant.mu0);

        // if point is inside mesh element (iq, jq),
        // check if trajectory hits the pole piece

        if ( imeshm)
        {
          if ( mag.iflag[(mag.jq-1)*mag.il+mag.iq] >= 10)  *ihitm = 1;
          break;
        }

        // if point is not inside mesh element (iq, jq),
        // search the surrounding elements and find a new one

        else
        {
          if ( mag.uq >  1.0001)
          {
            ++mag.jq;
            if ( mag.jq > mag.jl)
            {
              mag.imag = 0;
              break;
            }
          }
          else if ( mag.uq < -1.0001)
          {
            --mag.jq;
            if ( mag.jq < 1)
            {
              mag.imag = -1;
              break;
            }
          }
          else if ( mag.vq >  1.0001)
          {
            --mag.iq;
            if ( mag.iq < 1)
            {
              mag.imag  = 0;
              break;
            }
          }
          else if ( mag.vq < -1.0001 && mag.iq < mag.il) ++mag.iq;

          // if the element cannot be found, search the surrounding elements

          if ( ++nm > mag.il+mag.jl)
          {
            i1 = ( mag.iq > 2)         ? mag.iq-2 : 1;
            i2 = ( mag.iq < mag.il-1)  ? mag.iq+2 : mag.il;
            j1 = ( mag.jq > 2)         ? mag.jq-2 : 1;
            j2 = ( mag.jq < mag.jl-1)  ? mag.jq+2 : mag.jl;
            for (i = i1; i <= i2; ++i)
            for (j = j1; j <= j2; ++j)
            {
              k = compute_field_components
                 ( mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                   &mag.sl, &mag.uq, &mag.vq, i, j, mag.il, constant.mu0);
              if ( k)
              {
                mag.iq = i;
                mag.jq = j;
                goto label1;
              }
            }

            /* again if the element cannot be found, search the whole area */

            for (i = 1; i <= mag.il; ++i)
            for (j = 1; j <= mag.jl; ++j)
            {
              k = compute_field_components
                 ( mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                   &mag.sl, &mag.uq, &mag.vq, i, j, mag.il, constant.mu0);
              if ( k)
              {
                mag.iq = i;
                mag.jq = j;
                goto label1;
              }
            }
            error_message( "The mag-element where the ray lies not found"); 

            label1: break;
          }
        }
      }
      while (1);
    }
  }
}


// **********************************************************************
// **********************************************************************


// compute_next_step_of_trajectory_by_ps_method for computing the next
// step of trajectory using the power series method


void compute_next_step_of_trajectory_by_ps_method( double zexit, int itraj)

{
  double t, tm, veq2, aeq, ds, zq0, xq0, yq0, zdotq0, xdotq0, ydotq0;
  int    k;
  int    kexit = 0;

  // set time step t

  veq2 = ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq;
  t    = ray.t0;

  if ( ele.iele == 1)
  {
    aeq  = sqrt( ele.ez*ele.ez + ele.er*ele.er);
    ds   = ele.sl * param.dt;
    if ( aeq*ds > 1.e-5*veq2)  t = (-sqrt( veq2)+sqrt( veq2+2.0*aeq*ds))/aeq;
    else if ( veq2 > 0.0)  t = ds/sqrt( veq2);
    ray.t0 = t;
  }

  if ( mag.imag == 1)
  {
    ds = mag.sl*param.dt;
    tm = t;
    if ( veq2 > 0.0)  tm = ds/sqrt( veq2);
    if ( ele.iele != 1 || (ele.iele && tm < t))  t = tm; 
  }

  // set acceleration components x2, y2, z2, x3, y3 and z3

  zq0 = ray.zq;
  xq0 = ray.xq;
  yq0 = ray.yq;
  ray.rp = sqrt( xq0*xq0 + yq0*yq0);
  zdotq0 = ray.zdotq;
  xdotq0 = ray.xdotq;
  ydotq0 = ray.ydotq;

  start:
  set_acceleration_components();

  // compute next step of trajectory using the power series method

  ray.xq = xq0 + (ray.xdotq + (0.5*ray.x2+ray.x3*t/6.0)*t)*t;
  ray.yq = yq0 + (ray.ydotq + (0.5*ray.y2+ray.y3*t/6.0)*t)*t;
  ray.zq = zq0 + (ray.zdotq + (0.5*ray.z2+ray.z3*t/6.0)*t)*t;

  ray.rq  = sqrt( ray.xq*ray.xq + ray.yq*ray.yq);
  ray.thq = arctan2( ray.yq, ray.xq);

  ray.xdotq = xdotq0 + (ray.x2 + 0.5*ray.x3*t)*t;
  ray.ydotq = ydotq0 + (ray.y2 + 0.5*ray.y3*t)*t;
  ray.zdotq = zdotq0 + (ray.z2 + 0.5*ray.z3*t)*t;

  // if zq0 <= zexit and zq >= zexit, set ray.iexit = 1

  if ( kexit == 0 && ray.zq >= zexit && zq0 <= zexit)
  {
    ray.iexit = 1;
    t *= fabs(zexit-zq0)/(ray.zq-zq0);
    kexit = 1;
    goto start;
  }

  // if (param.sc = 'm', set space charge = ci * t at element (ele.iq, ele.jq)

  if ( param.lp == 'p' && param.sc == 'm')
  {
    k = (ele.jq-1)*ele.il + ele.iq;
    ele.rho[k] += ray.ci[itraj]*t;
  }
}


// **********************************************************************
// **********************************************************************


void set_acceleration_components()

{
  double cthq, sthq, cthq2, sthq2, ex, ey, exx, eyy, exy, exz, eyz,
         ext, eyt, ezt;

  // set sine and cosine values of ray.thq

  cthq  = cos(ray.thq);
  sthq  = sin(ray.thq);
  cthq2 = cthq * cthq;
  sthq2 = sthq * sthq;

  // if it is in the magnetic lens region (i.e. mag.imag == 1),
  // set accelerating terms for magnetic fields

  if ( mag.imag == 1 || mag.iaxb)
  {
    ex  = mag.er*cthq;
    ey  = mag.er*sthq;

    exx = mag.err*cthq2;
    eyy = mag.err*sthq2;

    exy = mag.err*sthq*cthq;
    exz = mag.ezr*cthq;
    eyz = mag.ezr*sthq;

    ray.x2  =     ey*ray.zdotq - mag.ez*ray.ydotq;
    ray.y2  = mag.ez*ray.xdotq -     ex*ray.zdotq;
    ray.z2  =     ex*ray.ydotq -     ey*ray.xdotq;

    ext = exx*ray.xdotq + exy*ray.ydotq +     exz*ray.zdotq;
    eyt = exy*ray.xdotq + eyy*ray.ydotq +     eyz*ray.zdotq;
    ezt = exz*ray.xdotq + eyz*ray.ydotq + mag.ezz*ray.zdotq;

    ray.x3  =     ey*ray.z2 + eyt*ray.zdotq - mag.ez*ray.y2 - ezt*ray.ydotq;
    ray.y3  = mag.ez*ray.x2 + ezt*ray.xdotq -     ex*ray.z2 - ext*ray.zdotq;
    ray.z3  =     ex*ray.y2 + ext*ray.ydotq -     ey*ray.x2 - eyt*ray.xdotq;
  }
  else
  {
    ray.x2 = 0.0;
    ray.y2 = 0.0;
    ray.z2 = 0.0;

    ray.x3 = 0.0;
    ray.y3 = 0.0;
    ray.z3 = 0.0;
  }

  // if it is in the electrostatic source region (i.e. ele.iele == 1),
  // set accelerating terms for electrostatic fields

  if ( ele.iele == 1)
  {
    ex  = ele.er*cthq;
    ey  = ele.er*sthq;

    exx = ele.err*cthq2;
    eyy = ele.err*sthq2;

    exy = ele.err*sthq*cthq;
    exz = ele.ezr*cthq;
    eyz = ele.ezr*sthq;

    ray.x2 += ex;
    ray.y2 += ey;
    ray.z2 += ele.ez;

    ray.x3 += exx*ray.xdotq + exy*ray.ydotq + exz*ray.zdotq;
    ray.y3 += exy*ray.xdotq + eyy*ray.ydotq + eyz*ray.zdotq;
    ray.z3 += exz*ray.xdotq + eyz*ray.ydotq + ele.ezz*ray.zdotq;
  }
}


// **********************************************************************
// **********************************************************************


void compute_trajectory_and_space_charge( int itraj, int ipt, int kk)

{
  double vi, xout, yout, xslope, yslope;

  // if kk == 1, set ray.zrint

  if ( kk == 1)
  {
    ray.zrint[1] = ray.zct[itraj];
    ray.zrint[2] = ray.rct[itraj];
  }

  if ( ipt)
  {
    printf( "     Computing rays  :   Ray %ld\r", itraj);
    fflush( stdout);
  }

  set_initial_velocity_of_trajectory( itraj, &vi); /* set initial velocity */

  // if potential is negative, abandon this trajectory

  if ( ele.vi < 0.0) return;

  compute_one_trajectory_by_ps_method( 0.0, ray.ren, &xout, &yout, 
                                       &xslope, &yslope, itraj, kk);

  ray.out[1][itraj] = xout;
  ray.out[2][itraj] = yout;
  ray.out[3][itraj] = xslope;
  ray.out[4][itraj] = yslope;

  if ( ray.iexit == 1) ray.lexit = itraj;

  if ( ipt && param.sc == 't') compute_current_over_velocity_for_ray_tube( itraj);
}


// **********************************************************************
// **********************************************************************


void set_initial_velocity_of_trajectory( int itraj, double *vi)

{
  int    i, j;
  int    imeshe = 0;
  double vdot;

  // case for electron source

  if ( param.el == 0)
  {
    // set coordinates zq and rq of initial trajectory

    ray.zq  = ray.zint[itraj];
    ray.rq  = ray.rint[itraj];
    ray.xq  = ray.rq;
    ray.yq  = 0.0;
    ray.thq = 0.0;

    // set initial velocity components

    for (j = 1; j <= 2; ++j)
    {
      for (i = ele.il; i >= 1; --i)
      {
        imeshe = compute_field_components
                 ( ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                   &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);

        if ( imeshe)
        {
          ele.iq = i;
          ele.jq = j;
          break;
        }
      }
      if ( imeshe) break;
    }
    if ( imeshe != 1) error_message( "Wrong initial trajectory conditions");

    *vi    = ele.vi;

    // if potential is negative, abandon this trajectory

    if ( ele.vi < 0.0) return;

    // if potential is positive, compute initial velocity components

    vdot = sqrt( 2.0*param.eta*ele.vi*(1.0+param.eps0*ele.vi));
    ray.zdotq = vdot*sqrt( 1.0-ray.sint[itraj]*ray.sint[itraj]);
    ray.xdotq = vdot*ray.sint[itraj];
    ray.ydotq = 0.0;
  }

  // case for electrostatic lens

  else

  {
    // set coordinates

    ray.xq  = ray.xqi[itraj];
    ray.yq  = ray.yqi[itraj];
    ray.zq  = ray.zqi[itraj];
    ray.rq  = sqrt( ray.xq*ray.xq +ray.yq*ray.yq);
    ray.thq = arctan2( ray.yq, ray.xq);

    // set velocity components

    ray.xdotq = ray.xdi[itraj];
    ray.ydotq = ray.ydi[itraj];
    ray.zdotq = ray.zdi[itraj];

    ele.iq = ele.iqi[itraj];
    ele.jq = ele.jqi[itraj];

    *vi = ( ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq)
        ? 1.0 : 0.0;
  }

  // initialise ray.zq0, ray.rq0, ray.iexit, ray.iright, ray.iouter,
  // ele.uq0, ele.jq0, mag.iq and mag.jq

  ray.zq0    = ray.zct[itraj];
  ray.rq0    = ray.rct[itraj];
  ray.iexit  = 0;
  ray.iright = 0;
  ray.iouter = 0;
  ele.uq0    = -1.0;
  ele.zcr[1] = ray.zq;
  ele.rcr[1] = ray.rq;
  if ( param.el == 0)
  {
    ele.jq0    = 1;
    mag.iq     = mag.il;
    mag.jq     = 1;
  }
  else
  {
    ele.jq0 = ele.jq;
    if ( param.m)
    {
      mag.iq = mag.iqi[itraj];
      mag.jq = mag.jqi[itraj];
    }
  }
}


// **********************************************************************
// **********************************************************************


// direct_access_write for writing unformatted data to a file
//                     in random access mode

//  fp    = file pointer
//  recno = record number
//  recl  = record length in bytes
//  a[]   = double precision array
//  is    = starting index of a[]
//  ie    = ending index   of a[]

void direct_access_write( FILE *fp, int recno, int recl, double a[],
     int is, int ie)

{
  int ier;
  int offset, offset2, nobj, is1, ie1;

  offset = (recno-1)*recl;

  nobj = 2*ray.nstep;  // maximum integer which the buffer handles

  offset2 = nobj*sizeof(double);

  for (is1 = is; is1 <= ie; is1 += nobj)
  {
    ie1 = is1 + nobj - 1;
    if ( ie1 > ie)  ie1 = ie;

    ier = fseek( fp, offset, SEEK_SET );
    if ( ier == -1)
    {
      printf( "recl    %5ld \n",   recl);
      printf( "recno   %5ld \n",  recno);
      printf( "offset  %5ld \n", offset);
      error_message( "in fseek in direct access write");
    }

    ier = fwrite( (void*)&a[is1], sizeof(double), (int)(ie1-is1+1), fp);
    if ( ier==-1) error_message( "in writing in direct access write");
    offset += offset2;
  }
}


// **********************************************************************
// **********************************************************************


// compute_current_over_velocity_for_ray_tube for computing value
// of current over velocity for each ray tube


void compute_current_over_velocity_for_ray_tube( int itraj)

{
  double cit, sig, re, zu, ru, su, zl, rl, sl, zc, rc, alpha, beta;
  int    j, jtmax, iu, il;

  // set cit = current of the ray tube

  cit = ray.ci[itraj];

  // set mesh element number jtmax specifying the length of ray tube

  jtmax = ( ele.jqmax < ele.jqmax0) ? ele.jqmax : ele.jqmax0;

  // loop for each mesh element along the ray tube

  for (j = 2; j <= jtmax; ++j)
  {
    // set the typical thermal velocity ray sig

    sig = ray.sigma[j];

    // set zu, zl = z coordinates for upper and lower intersections
    //     ru, rl = r coordinates for upper and lower intersections
    //     su, sl = angles between ray and z aixs for upper and lower intersections
    //     iu, il = mesh element numbers for upper and lower intersection

    if ( ele.rcr[j] >= ele.rcr0[j])
    {
      zu = ele.zcr[j];
      ru = ele.rcr[j];
      su = ele.scr[j];
      iu = ele.icr[j];
      zl = ele.zcr0[j];
      rl = ele.rcr0[j];
      sl = ele.scr0[j];
      il = ele.icr0[j];
    }
    else
    {
      zu = ele.zcr0[j];
      ru = ele.rcr0[j];
      su = ele.scr0[j];
      iu = ele.icr0[j];
      zl = ele.zcr[j];
      rl = ele.rcr[j];
      sl = ele.scr[j];
      il = ele.icr[j];
    }

    // set zc, rc = z and r coordinates for central point of the ray tube
    //     re     = half-width of the ray tube

    if ( itraj == 1)
    {
      zc = ele.zcr0[j];
      rc = 0.0;
      su = ele.scr[j];
      sl = 0.0;
      alpha = 0.0;     // angle of ray tube relative to z axis
      re = ele.rcr[j];
    }
    else
    {
      zc    = 0.5*(zu+zl);
      rc    = 0.5*(ru+rl);
      alpha = 0.5*(su+sl);            // angle of ray tube relative to z axis
      beta  = arctan2(zu-zl, ru-rl);  // angle of intersection plane relative to z axis
      re    = (ru-rc)*cos(alpha+beta);
    }

    // compute current over velocity at column j caused by ray tube itraj

    compute_i_over_v_in_one_mesh_column
      ( cit, zc, rc, zu, ru, su, iu, zl, rl, sl, il, alpha, re, sig, j, itraj);
  }

  // update jqmax0, zcr0, rcr0, scr0 and icr0

  ele.jqmax0 = ele.jqmax;
  for (j = 1;  j <= ele.jqmax; ++j)
  {
    ele.zcr0[j] = ele.zcr[j];
    ele.rcr0[j] = ele.rcr[j];
    ele.scr0[j] = ele.scr[j];
    ele.icr0[j] = ele.icr[j];
  }
}


// **********************************************************************
// **********************************************************************


// compute_i_over_v_in_one_mesh_column for computing value of current
// over velocity in column j caused by ray no. itraj


void compute_i_over_v_in_one_mesh_column
     ( double cit, double zc, double rc, double zu, double ru, double su,
       int iu, double zl, double rl, double sl, int il,
       double alpha, double re, double sigma, int j, int itraj)

{
  double res, tarea, rex, x0, y0;
  int    i, ix[9], i0;
  double rsig[5], zx[9], rx[9], sx[9], cix[8];

  // if re/sig > 10, set the charge per unit charge without thermal
  // velocity effect

  res = ( fabs(sigma) <= 0.1*fabs(re)) ? 10.0 : fabs(re/sigma);

  if ( res >= 10.0)
  {

    tarea = compute_cross_section_area_of_ray_tube( zu, ru, zl, rl);
    set_i_over_v_in_relevant_elements
      ( tarea, cit, zu, ru, su, iu, zl, rl, sl, il, j);
  }

  // if re/sigma < 10, set the charge per unit length with thermal
  // velocity effect taken into account

  else
  {
    calculate_ratio_of_r_and_sigma( rsig, res);

    // subdivide the ray tube into four rings (seven sub ray tubes) holding
    // the current densities j0, 0.75j0, 0.5j0 and 0.25j0 respectively
    // zx[1]-[7], rx[1]-[7], sx[1]-[7] and ix[1]-[7] are the z positions,
    // r positions, slopes and mesh element numbers of these sub ray tubes

    for (i = 1; i <= 4; ++i)
    {
      rex = rsig[i] * sigma;
      calculate_intersection_point( &x0, &y0, &i0, zc, rc, alpha, rex, j, 1.0);
      zx[i+4] = x0;
      rx[i+4] = y0;
      sx[i+4] = su;
      ix[i+4] = i0;
      if ( itraj == 1)
      {
        zx[5-i] = zc;
        rx[5-i] = 0.0;
        sx[5-i] = 0.0;
        ix[5-i] = ele.il;
      }
      else
      {
        calculate_intersection_point( &x0, &y0, &i0, zc, rc, alpha, rex, j, -1.0);
        zx[5-i] = x0;
        rx[5-i] = y0;
        sx[5-i] = sl;
        ix[5-i] = i0;
      }
    }

    // assign the appropriate currents cix[1]-[7] to these sub ray tubes

    assign_appropriate_currents( cix, zx, rx, cit);

    // set charge per unit lengths in the elements by these sub ray tubes

    for (i = 1; i <= 7; ++i)
    {
      tarea = compute_cross_section_area_of_ray_tube
              ( zx[i+1], rx[i+1], zx[i], rx[i]);
      set_i_over_v_in_relevant_elements( tarea, cix[i], zx[i+1], rx[i+1],
               sx[i+1], ix[i+1], zx[i], rx[i], sx[i], ix[i], j);
    }
  }
}


// **********************************************************************
// **********************************************************************


// compute_cross_section_area_of_ray_tube for computing the cross-section
// area of the ray tube


double compute_cross_section_area_of_ray_tube
       ( double zu, double ru, double zl, double rl)

{
  double area, r0, zc, rc;

  if ( ru * rl >= 0.0)  // case when ru and rl are on the same side of z axis
  {
    r0   = ( param.sym) ? 0.5*(fabs(ru+rl)) : 1.0;
    area = r0*calculate_line_length( zu, ru, zl, rl);
  }
  else  // case when ru and rl are on the opposite side of z axis
  {
    set_intersection_coordinates_between_two_lines
      ( &zc, &rc, zu, ru, zl, rl, zu, 0.0, zl, 0.0);
    if ( param.sym)
      area = 0.5*fabs(ru)*calculate_line_length( zu, ru, zc, 0.0)
           + 0.5*fabs(rl)*calculate_line_length( zl, rl, zc, 0.0);
    else
      area = calculate_line_length( zu, ru, zc, 0.0)
           + calculate_line_length( zl, rl, zc, 0.0);
  }

  return area;
}


// **********************************************************************
// **********************************************************************


// set_i_over_v_in_relevant_elements for setting the charge per
// unit length in column j by a ray tube


void set_i_over_v_in_relevant_elements
     ( double tarea, double cit, double zu, double ru, double su,
       int iu, double zl, double rl, double sl, int il, int j)

{
  int    i, k, ij0, k0, il0, iu0, ij;
  double zc, rc;

  // set two integers ij0 and k0

  ij0 = (j+j-1)*ele.ip;
  k0  = (j-1)*ele.il;

  // case when ray tube is on the positive plane

  if ( ru >= 0.0 && rl >= 0.0)
  {
    il0 = ( il < ele.il) ? il+1 : ele.il;
    iu0 = ( iu > 1) ? iu-1 : 1;
    for (i = il0; i >= iu0; --i)
    {
      k  = k0 + i;
      ij = ij0 + i + i - 1;
      set_i_over_v_in_one_element( tarea, cit, zu, ru, su, zl, rl, sl, k, ij);
    }
  }

  // case when ru and rl are on the negative plane

  else if ( ru <= 0.0 && rl <= 0.0)
  {
    iu0 = ( iu < ele.il) ? iu+1 : ele.il;
    il0 = ( il > 1) ? il-1 : 1;
    for (i = iu0; i >= il0; --i)
    {
      k  = k0 + i;
      ij = ij0 + i + i - 1;
      set_i_over_v_in_one_element( tarea, cit, zl, -rl, -sl, 
        zu, -ru, -su, k, ij);
    }
  }

  // case the ray tube crosses the axis

  else
  {
    set_intersection_coordinates_between_two_lines
      ( &zc, &rc, zu, ru, zl, rl, zu, 0.0, zl, 0.0);

    // for the part on the positive plane

    iu0 = (iu > 1) ? iu-1 : 1;
    for (i = ele.il; i >= iu0; --i)
    {
      k  = k0 + i;
      ij = ij0 + i + i - 1;
      set_i_over_v_in_one_element( tarea, cit, zu, ru, su, zc, 0.0, 0.0, k, ij);
    }

    // for the part on the negative plane

    il0 = (il > 1) ? il-1 : il;
    for (i = ele.il; i >= il0; --i)
    {
      k  = k0 + i;
      ij = ij0 + i + i - 1;
      set_i_over_v_in_one_element( tarea, cit, zl, -rl, -sl, 
        zc, 0.0, 0.0, k, ij);
    }
  }
}


// **********************************************************************
// **********************************************************************


// set_i_over_v_in_one_element for setting the value
// of current over velocity in one element


void set_i_over_v_in_one_element( double tarea, double cit,
     double zu, double ru, double su, double zl, double rl, double sl,
     int k, int ij)

{
  double zmu, rmu, vmu, zml, rml, vml, dumu, duml, dlmu, dlml, dmul,
         zu0, ru0, vu, zl0, rl0, vl, carea, v0, sul, szr, vel;


  // set coordinates and potential at upper and lower mesh points of element

  zmu = ele.z[ij];
  rmu = ele.r[ij];
  vmu = ele.v[ij]-ele.vcat;
  zml = ele.z[ij+2];
  rml = ele.r[ij+2];
  vml = ele.v[ij+2]-ele.vcat;

  // set lengths from the ray tube to the upper and lower mesh points

  dumu = calculate_line_length( zu, ru, zmu, rmu);
  duml = calculate_line_length( zu, ru, zml, rml);
  dlmu = calculate_line_length( zl, rl, zmu, rmu);
  dlml = calculate_line_length( zl, rl, zml, rml);
  dmul = calculate_line_length( zmu, rmu, zml, rml);

  // if ray tube is between the upper and lower mesh points
  // set the value of current over velocity

  if ( (dumu <= dmul && duml <= dmul)
    || (dlmu <= dmul && dlml <= dmul)
    || (duml >  dmul && dlmu >  dmul && duml > dumu && dlmu > dlml))
  {
    // set coordinates and potential on upper point inside element k

    if ( dumu <= dmul && duml <= dmul)
    {
      zu0 = zu;
      ru0 = ru;
      vu  = vmu + (vml-vmu)*dumu/dmul;
    }
    else
    {
      zu0 = zmu;
      ru0 = rmu;
      vu  = vmu;
    }

    // set coordinates and potential on lower point inside element k

    if ( dlmu <= dmul && dlml <= dmul)
    {
      zl0 = zl;
      rl0 = rl;
      vl  = vmu + (vml-vmu)*dlmu/dmul;
    }
    else
    {
      zl0 = zml;
      rl0 = rml;
      vl  = vml;
    }

    // calculate area of the part of ray tube inside element k

    if ( param.sym)
      carea = 0.5*(ru0+rl0)*calculate_line_length( zu0, ru0, zl0, rl0);
    else
      carea = calculate_line_length( zu0, ru0, zl0, rl0);

    // set the velocity vel of that part of ray tube

    v0  = 0.5*(vu+vl);

    // if potential is negative, abandon this part of ray tube

    if ( v0 < 0.0) return;

    sul = 0.5*(su+sl);
    szr = arctan2( zmu-zml, rmu-rml);
    vel = sqrt( 2.0*param.eta*v0)*cos(sul+szr);

    // store the value of current over velocity in rho[k]

    if ( vel > 0.0)
    {
      if ( tarea > 0.0) ele.rho[k] += cit*carea/(vel*tarea);
      else ele.rho[k] += cit/vel;
    }
  }
}


// **********************************************************************
// **********************************************************************


// calculate_ratio_of_r_and_sigma for calculating value of r/sigma
// corresponding to j0, 0.75j0, 0.5j0 and 0.25j0 from re/sigma
// the reference paper is Cutler and Hines: Proc IRE, 43, p. 307, 1955


void calculate_ratio_of_r_and_sigma( double rsig[], double res)

{
  double rsx1[12] = { 0.0, 0.52, 0.62, 0.96, 1.70, 2.76, 3.80, 4.81, 5.82,
                      6.82, 7.83, 8.83};
  double rsx2[12] = { 0.0, 0.97, 1.14, 1.65, 2.50, 3.56, 4.57, 5.59, 6.60,
                      7.60, 8.61, 9.62};
  double rsx3[12] = { 0.0, 1.39, 1.60, 2.21, 3.16, 4.21, 5.21, 6.25, 7.26,
                      8.27, 9.28, 10.28};
  double rsx4[12] = { 0.0, 1.97, 2.17, 3.00, 4.00, 5.03, 6.04, 7.05, 8.06,
                      9.07, 10.08, 11.09};
  int    ires;

  ires = (int)res + 1;
  if ( ires < 1)  ires = 1;
  if ( ires > 10) ires = 10;
  rsig[1] = rsx1[ires] +(rsx1[ires+1]-rsx1[ires])*(res-(double)(ires-1));
  rsig[2] = rsx2[ires] +(rsx2[ires+1]-rsx2[ires])*(res-(double)(ires-1));
  rsig[3] = rsx3[ires] +(rsx3[ires+1]-rsx3[ires])*(res-(double)(ires-1));
  rsig[4] = rsx4[ires] +(rsx4[ires+1]-rsx4[ires])*(res-(double)(ires-1));
}


// **********************************************************************
// **********************************************************************


// calculate_intersection_point for calculating the z and r coordinates
// for the intersection point between a sub ray tube and the mid plane


void calculate_intersection_point( double *x0, double *y0,
     int *i0, double zc, double rc, double alpha, double r,
     int j, double asign)

{
  int    i, ij0, ij, flag = 0;
  double z0, r0, zx, rx, z1, r1, z2, r2, xc, yc, sc1, sc2, s12;

  // set an integer ij0

  ij0 = (j + j - 1) * ele.ip;

  // set z and r coordinates of the ray tube (z0, r0)
  // zx and rx are the coordinates at one point on ray tube cross section

  z0 = zc - asign*r*sin(alpha);
  r0 = rc + asign*r*cos(alpha);
  zx = z0 + 0.001*cos(alpha);
  rx = r0 + 0.001*sin(alpha);

  // loop along the mid plane of elements from ele.il to 1 to find
  // the intersection point with the ray tube

  for (i = ele.il; i >= 1; --i)
  {
    ij = ij0 + i + i - 1;
    z1 = ele.z[ij];
    r1 = ele.r[ij];
    z2 = ele.z[ij+2];
    r2 = ele.r[ij+2];
    set_intersection_coordinates_between_two_lines
      ( &xc, &yc, z0, r0, zx, rx, z1, r1, z2, r2);
    if ( yc < 0)  set_intersection_coordinates_between_two_lines
                 ( &xc, &yc, z0, r0, zx, rx, z1, -r1, z2, -r2);
   
    sc1 = calculate_line_length( xc, fabs(yc), z1, r1);
    sc2 = calculate_line_length( xc, fabs(yc), z2, r2);
    s12 = calculate_line_length( z1, r1, z2, r2);

    if ( sc1 <= s12 && sc2 <= s12)
    {
      *x0 = xc;
      *y0 = yc;
      *i0 = i;
      flag = 1;
    }
  }

  // if no intersection (flag = 0), set y0 = r0 as approximate value

  if ( flag == 0)
  {
    *x0 = ele.z[ij0+1];
    *y0 = ele.z[ij0+1];
    *i0 = 1;

    for (i = ele.il; i >= 1; --i)
    {
      ij = ij0 + i + i - 1;
      z1 = ele.z[ij];
      r1 = ele.r[ij];
      z2 = ele.z[ij+2];
      r2 = ele.r[ij+2];
      if ( r0 <= r1 && r0 >= r2)
      {
        *x0 = ( r2 == r1) ? 0.5*(z1+z2) : z1 + (z2-z1)*(r0-r1)/(r2-r1);
        *y0 = r0;
        *i0 = i;
      }
    }
  }
}


// **********************************************************************
// **********************************************************************


// assign_appropriate_currents for assigning the current values into
// the sub ray tubes


void assign_appropriate_currents( double cix[],
     double zx[], double rx[], double cit)

{
  double csum = 0.0, cj0, area, cur[8];
  int    i;

  // loop for each of 7 sub ray tubes

  for (i = 1; i <= 7; ++i)
  {
    if ( i == 1 || i == 7) cj0 = 0.25;
    if ( i == 2 || i == 6) cj0 = 0.5;
    if ( i == 3 || i == 5) cj0 = 0.75;
    if ( i == 4)           cj0 = 1.0;

    // calculate the area of cross section for each sub ray tube
    // set cur  = cj0 * area
    //     csum = sum of cur

    area = compute_cross_section_area_of_ray_tube
       ( zx[i+1], rx[i+1], zx[i], rx[i]);
    cur[i] = cj0 * area;
    csum += cur[i];
  }

  // calculate the current value for each sub ray tube

  for (i = 1; i <= 7; ++i)  cix[i] = cit*cur[i]/csum;
}


// **********************************************************************
// **********************************************************************


// set_space_charge_densities for setting the space charge densities
// in each element from the values of current over velocity


void set_space_charge_densities()

{
  int   i, j, k, k0;

  for (j = 2; j <= ele.jl; ++j)
  {
    k0 = (j-1)* ele.il;
    for (i = 1; i <= ele.il; ++i)
    {
      k = k0 + i;
      if ( param.sc == 't')
      {
        if ( param.sym)
          ele.rho[k] = ele.rho[k]/(2.0*constant.pi*ele.area[k]);
        else
          ele.rho[k] = ele.rho[k]/ele.area[k];
      }
      else
        ele.rho[k] = ele.rho[k]/ele.vol[k];
    }
  }
}


// **********************************************************************
// **********************************************************************


// set_space_charge_densities_adjacent_to_cathode for resetting
// the space charge densities in the elements adjacent to cathode


void set_space_charge_densities_adjacent_to_cathode()

{
  int    i, l, ip1, ipi, icl, ia, ib, ic, ii;
  int    n, k, ip2, icat;
  double *semm, *seml, *cj0, dx, dy, ds, x1, y1, x2, y2,
         x3, y3, x4, y4, z0, r0, x0, y0, sem0, cjsum, v0, rhoa, rhob;
  double area1, area2, cj1, cj2, rho1, rho2;

  if ( param.sc == 't')
  {
    semm = new_double_vector( 0, arrd.imm+1);
    seml = new_double_vector( 0, arrd.lmax+1);
    cj0  = new_double_vector( 0, arrd.imm+1);

    // set cumulative mesh lengths for the mesh points along first column

    ip1 = ele.ip - 1;
    semm[ele.ip] = 0.0;
    for (i = ip1; i >= ray.ic0; --i)
    {
      ipi = ele.ip + i;
      dx = ele.z[ipi] - ele.z[ipi+1];
      dy = ele.r[ipi] - ele.r[ipi+1];
      semm[i] = semm[i+1] + sqrt(dx*dx+dy*dy);
    }

    // set cumulative ray tube widths along first mesh column

    z0 = ele.z[ele.ip+ele.ip];
    r0 = 0.0;
    for (l = 1; l <= ray.lti; ++l)
    {
      x1 = ray.zct[l];
      y1 = ray.rct[l];
      x2 = ray.zint[l];
      y2 = ray.rint[l];
      for (i = 1; i <= ip1; ++i)
      {
        ipi = ele.ip + i;
        x3 = ele.z[ipi];
        y3 = ele.r[ipi];
        x4 = ele.z[ipi+1];
        y4 = ele.r[ipi+1];
        set_intersection_coordinates_between_two_lines
          ( &x0, &y0, x1, y1, x2, y2, x3, y3, x4, y4);
        if ( (x3-x0)*(x4-x0) <= 0.0 && (y3-y0)*(y4-y0) <= 0.0)
        {
          dx = x0 - z0;
          dy = y0 - r0;
          ds = sqrt( dx*dx + dy*dy);
          z0 = x0;
          r0 = y0;
          break;
        }
      }
      seml[l] = (l == 1) ? ds : seml[l-1] + ds;
    }

    // set average current densities for each element adjacent to cathode

    for (i = ele.ip; i > ray.ic0; --i)
    {
      cjsum = 0.0;
      if ( i == ele.ip)
      {
        for (l = 1; l <= ray.lti; ++l)
        if ( seml[l] <= semm[i-1])
        {
          sem0 = ( l == 1) ? seml[l] : seml[l] - seml[l-1];
          cjsum += ray.cj[l]*sem0;
        }
        else
        {
          sem0 = ( l == 1) ? semm[i-1] : semm[i-1] - seml[l-1];
          cjsum += ray.cj[l]*sem0;
          break;
        }
      }
      else
      {
        for (l = 1; l <= ray.lti; ++l)
        {
          if ( seml[l] > semm[i])
          {
            if ( l == 1)  sem0 = semm[i];
            else  sem0 = ( seml[l-1] > semm[i]) ? seml[l-1] : semm[i];

            if ( seml[l] <= semm[i-1])  cjsum += ray.cj[l]*(seml[l]-sem0);
            else
            {
              cjsum += ray.cj[l]*(semm[i-1]-sem0);
              break;
            }
          }
        }
      }
      cj0[i] = cjsum / (semm[i-1] - semm[i]);
    }

    // set space charge densities in elements adjacent to cathode

    icl = (ray.ic0+1)/2;
    ia = ele.ip + ele.ip;
    for (i = ele.il; i >= icl; --i)
    {
      ii = i + i + 1;
      ib = ia - 1;
      v0 = 0.5*(ele.v[ia]+ele.v[ib])-ele.vcat;
      rhoa = (v0 <= 0.0) ? 0.0 : cj0[ii]/sqrt(2.0*param.eta*v0);
      ic = ib - 1;
      v0 = 0.5*(ele.v[ib]+ele.v[ic])-ele.vcat;
      rhob = (v0 <= 0.0) ? 0.0 : cj0[ii-1]/sqrt(2.0*param.eta*v0);
      ele.rho[i] = 0.5*(rhoa+rhob);
      ia = ic;
    }

    delete_double_vector( semm, 0);
    delete_double_vector( seml, 0);
    delete_double_vector( cj0, 0);
  }
  else
  {
    // loop along cathode surface

    ip1 = ele.ip - 1;
    ip2 = ele.ip - 2;
    l   = 0;
    ic  = ip1*cathode.kt;
    for (i = ip2; i >= ray.ic0; i -= 2)
    {
      // set the cathode area

      area1 = area2 = 0.0;
      for (k = 1; k <= cathode.kt; ++k)
      {
        area1 += cathode.si[ic];
        --ic;
      }
      for (k = 1; k <= cathode.kt; ++k)
      {
        area2 += cathode.si[ic];
        --ic;
      }

      // check if it is an emission area

      icat = 0;
      for (n = 1; n <= cathode.num; ++n)
        if ( i >= cathode.it[n][1] && i < cathode.it[n][2])  icat = 1;

      if ( icat)
      {
        // set the current density (1)

        if ( arrd.kk == 1)
        {
          cj1 = ray.ci[l+1]/area1;
          ++l;
        }
        else if ( arrd.kk == 2)
        {
          cj1 = (ray.ci[l+1]+ray.ci[l+2])/area1;
          l += 2;
        }
        else
        {
          cj1 = (ray.ci[l+1]+ray.ci[l+2]+ray.ci[l+3]+ray.ci[l+4])/area1;
          l += 4;
        }

        // set the space charge density (1)

        ia = i + ele.ip + 1;
        ib = ia + 1;
        v0 = 0.5*(ele.v[ia]+ele.v[ib])-ele.vcat;
        rho1 = (v0 <= 0.0) ? 0.0 : cj1/sqrt(2.0*param.eta*v0);

        // set the current density (2)

        if ( arrd.kk == 1)
        {
          cj2 = ray.ci[l+1]/area2;
          ++l;
        }
        else if ( arrd.kk == 2)
        {
          cj2 = (ray.ci[l+1]+ray.ci[l+2])/area2;
          l += 2;
        }
        else
        {
          cj2 = (ray.ci[l+1]+ray.ci[l+2]+ray.ci[l+3]+ray.ci[l+4])/area2;
          l += 4;
        }

        // set the space charge density (2)

        ib = ia ;
        ia = ib - 1;
        v0 = 0.5*(ele.v[ia]+ele.v[ib])-ele.vcat;
        rho2 = (v0 <= 0.0) ? 0.0 : cj2/sqrt(2.0*param.eta*v0);

        // set the overall space charge density

        ele.rho[(i+1)/2] = 0.5*(rho1+rho2);
      }
    }
  }
}


// **********************************************************************
// **********************************************************************


// set_space_charge_terms_used_in_fe_equations for setting the space
// charge terms q[] from the space charge density array rho[]


void set_space_charge_terms_used_in_fe_equations()

{
  int    i, j, k, l, m, n, ij9, im, iw;
  double x, y, fz0, fr0, gz0, gr0, fz, fr, gz, gr, cj, r0, cd[MNG+1], sm;


  // initialize space charge terms q[] to zero

  ij9 = 9*ele.il*ele.jl;
  for (i = 1; i <= ij9; ++i)  ele.q[i] = 0.0;

  // loops for every element

  k = 1;
  l = 0;
  for (j = 1; j <= ele.jl; ++j)
  for (i = 1; i <= ele.il; ++i)
  {
    // set mapping coefficients for each element

    set_mapping_coefficients_for_one_element( ele.amap, ele.bmap, i, j, ele.il);

    // calculate coefficients of space charge terms for every gaussian point

    im = 0;
    for (n = 1; n <= NG; ++n)
    {
      y = gauss.xg[n];
      fz0 =  map.b2 + 2.0*map.b5*y;
      fr0 = -map.a2 - 2.0*map.a5*y;
      gz0 = -map.b1 - (map.b3+map.b7*y)*y;
      gr0 =  map.a1 + (map.a3+map.a7*y)*y;
      for (m = 1; m <= NG; ++m)
      {
        x  = gauss.xg[m];
        fz = fz0 + (map.b3+map.b6*x+2.0*(map.b7+map.b8*x)*y)*x;
        fr = fr0 - (map.a3+map.a6*x+2.0*(map.a7+map.a8*x)*y)*x;
        gz = gz0 - 2.0*(map.b4+(map.b6+map.b8*y)*y)*x;
        gr = gr0 + 2.0*(map.a4+(map.a6+map.a8*y)*y)*x;
        cj = fz*gr-fr*gz;
        if ( param.sym)
          r0 = map.b0 + (map.b1+map.b3*y+(map.b4+map.b6*y)*x)*x
             + (map.b2+(map.b5+(map.b7+map.b8*x)*x)*y)*y;
        else  r0 = 1.0;
        cd[++im] = r0*cj;
      }
    }

    // calculate coefficients q

    for (n = 1; n <= 9; ++n)
    {
      iw = (n-1)*MNG;
      sm = 0.0;
      for (m = 1; m <= MNG; ++m)  sm += cd[m]*gauss.tt[iw+m];
      ele.q[l+n] = -sm*ele.rho[k];
    }
    ++k;
    l += 9;
  }
}


// **********************************************************************
// **********************************************************************


int converged( void)

{
  int    iconv, iadj;
  double rsum = 0.0, errr = 0.0;
  int    j;

  // compute the errors of current and beam envelope in succesive iterations

  if ( param.el == 0)
    cathode.err_cur = ( param.iter <= 1) ? 1.0 :
                      fabs(cathode.cur - cathode.curold)/cathode.cur;

  for (j = 1; j <= ele.jl; ++j)
  if ( ray.ren[j] != 1.e6)
  {
    rsum += fabs(ray.ren[j]);
    errr += fabs(ray.ren[j]-ray.renold[j]);
  }
  ray.err_ren = fabs(errr/rsum);

  // write out the convergence errors

  if ( param.el == 0)
  {
    if ( lmis.icur == 0)
    {
      // for LMIS, adjust lmis.coef from the computed current cathode.cur
      // comparing with the specified value lmis.cur

      iadj = 0;
      if ( param.lmis == 'y' && lmis.cur > 0.0 && param.iter > 1)
      {
        if ( fabs(cathode.cur-lmis.cur) > 0.01*lmis.cur)
        {
          iadj = 1;
          lmis.coef *= lmis.cur*lmis.cur/(cathode.cur*cathode.cur);
        }
      }

      if ( iadj)  printf("\nLMIS Coef = %9.3e A/cm2\n",1.e-4*lmis.coef);

      printf( "     Computing errors:"
              "   Current%8.4f   Envelope%8.4f\n",
              cathode.err_cur, ray.err_ren);

      // rotational symmetric case, with axis

      if ( param.sym == 1 && param.axis == 1)
      {
        if ( cathode.cur < 1.e-8)
          printf( "\n     Current = %12.5lf pA\n", 1.e12*cathode.cur);
        else  if ( cathode.cur > 1.e-2)
          printf( "\n     Current = %12.5lf A\n", cathode.cur);
        else
          printf( "\n     Current = %12.5lf uA\n", 1.e6*cathode.cur);
      }

      // planar symmetry case, with axis

      else if ( param.sym == 0 && param.axis == 1)
      {
        if ( cathode.cur < 0.5e-8)
          printf( "\n     Current = %11.4lf pA/m\n", 2.0e12*cathode.cur);
        else  if (cathode.cur > 0.5e-2)
          printf( "\n     Current = %11.4lf  A/m\n", 2.0*cathode.cur);
        else
          printf( "\n     Current = %11.4lf uA/m\n", 2.0e6*cathode.cur);
      }

      // planar symmetry case, without axis

      else if ( param.sym == 0  &&  param.axis == 0 )
      {
        if ( cathode.cur < 1.0e-8)
          printf( "\n     Current = %11.4lf pA/m\n", 1.0e12*cathode.cur);

        else  if ( cathode.cur > 1.0e-2)
          printf( "\n     Current = %11.4lf  A/m\n", 1.0*cathode.cur);

        else
          printf( "\n     Current = %11.4lf uA/m\n", 1.0e6*cathode.cur);
      }

      else
        printf( "\nError - invalid symmetry conditions\n");

      iconv = ( cathode.err_cur<=param.epsc && ray.err_ren<=param.epst) ? 1 : 0;

      if ( iadj && iconv)
      {
          lmis.coef *= lmis.cur/cathode.cur;
          iconv = 0;
      }
    }
    else
    {
      lmis.icoef = 1;
      lmis.icur  = 0;
      lmis.coef  = lmis.coefx;

      iconv = 0;

      printf( "\nLMIS Coef         = %9.3e A/cm2",1.e-4*lmis.coefx);
      printf( " Error of envelope =%7.4lf\n", ray.err_ren);
    }

    // reset cathode.curold

    cathode.curold = cathode.cur;
  }
  else
  {
    printf ( "\nError of envelope =%7.4f\n", ray.err_ren);
    iconv = (ray.err_ren <= param.epst) ? 1 : 0;
  }

  // reset ray.renold

  for (j = 1; j <= ele.jl; ++j)
  ray.renold[j] = ray.ren[j];

  return iconv;
}


// **********************************************************************
// **********************************************************************


               // Step 4 - Write Out the Computed Results


void write_out_results()

{
  printf( "\nStep 4 - Writing Out Results\n\n");

  write_out_source_parameters();

  if ( param.lp == 'p')  write_out_trajectories_at_exit_plane();

  write_out_potentials();
}


// **********************************************************************
// **********************************************************************


void write_out_source_parameters()

{
  int    i, ipjp;
  double arc_length_min, arc_length_max, arc0, rc0, cj0;

  // write out titles and headings on par_file

  fputs( title.titlee, par_file);

  if ( param.m == 1)
  {
    fputs( title.titlem, par_file);
    fprintf( par_file, "\n");
  }
  else fprintf( par_file,"\n\n");

  fprintf( par_file,"Axial potential distribution in electron source\n\n");

  if ( param.units == 'u')
  fprintf( par_file, "      Z(microns)            V(Volts)\n\n");
  else
  fprintf( par_file, "  Z(millimetres)            V(Volts)\n\n");

  // write out the axial potential distribution

  ipjp = ele.ip * ele.jp;
  for (i = ele.ip; i <= ipjp; i += ele.ip)
  if ( param.units == 'u')
    fprintf( par_file, " %15.6lf%20.11e\n",1.e6*ele.z[i], ele.v[i]);
  else
    fprintf( par_file, " %15.9lf%20.11e\n",1.e3*ele.z[i], ele.v[i]);

  fprintf( par_file, "                                                  ");
  fprintf( par_file, "                          1\n\n\n 1111\n\n");

  // write out main source parameters

  if ( param.el)
    fprintf( par_file, "Main Electrostatic Lens Parameters :\n\n");
  else
    fprintf( par_file, "Main Source Parameters :\n\n");

  // write out input data

  fprintf( par_file, "\nInput Data:\n-----------\n\n");

  if ( param.sym)
  {
    if ( param.el)  fprintf( par_file, "Rotational Symmetry Lens\n\n");
    else            fprintf( par_file, "Rotational Symmetry Source\n\n");
  }
  else
  {
    if ( param.el)  fprintf( par_file, "Planar Symmetry Lens\n\n");
    else            fprintf( par_file, "Planar Symmetry Source\n\n");
  }

  if ( param.units == 'm')  fprintf( par_file, "Units          millimetres\n\n");
  else                      fprintf( par_file, "Units          microns\n\n");

  if ( param.el == 0)
  {
    if ( param.icat == 'y')
    {
      for (i = 1; i <= cathode.num; ++i)
      {
        fprintf( par_file, "\n   Cathode Region (Mesh Line Number)    = %6ld%6ld\n\n",
                 (cathode.it[i][1]+1)/2,(cathode.it[i][2]+1)/2);
        if ( cathode.cjab[i] > 0.0)
        fprintf( par_file, "   Emission Ability           (A/cm**2) = %12.3lf\n",
                 1.e-4*cathode.cjab[i]);
        else
        {
          fprintf( par_file, "   Temperature                      (K) = %12.3lf\n",
                   cathode.tc[i]);
          fprintf( par_file, "   Work Function                   (eV) = %12.3lf\n",
                   cathode.w[i]);
          if ( param.electron)
          fprintf( par_file, "   Richardson Constant   (A/cm**2/K**2) = %12.3lf\n",
                   1.e-4*cathode.a[i]);
        }
      }

      if ( param.gion == 'y')
      {
        fprintf( par_file, "\nGas Ion Emission:\n");
        fprintf( par_file, "\n   Ion Charge                           = %9.3lf of proton",
                 param.eion);
        fprintf( par_file, "\n   Ion Mass                             = %9.3lf of proton",
                 param.mion);
        fprintf( par_file, "\n   Ionisation Potential             (V) = %9.3lf",
                 param.vion);
        fprintf( par_file, "\n   Emission Constant          (A/cm**2) = %11.3e\n\n",
                 param.aion);
      }
    }
    else
    {
      fprintf( par_file, "Liquid Metal Ion Emission:\n");
      fprintf( par_file, "\n   Ion Charge                           = %9.3lf of proton",
               param.eion);
      fprintf( par_file, "\n   Ion Mass                             = %9.3lf of proton",
               param.mion);
      fprintf( par_file, "\n   Temperature              (degrees K) = %9.3lf",
               lmis.t);
      fprintf( par_file, "\n   Ionisation Potential             (V) = %9.3lf",
               lmis.vi);
      fprintf( par_file, "\n   Work Function                   (eV) = %9.3lf",
               lmis.w);
      fprintf( par_file, "\n   Heat of Evaporation             (eV) = %9.3lf",
               lmis.h);
      if ( lmis.cur > 0.0)
      fprintf( par_file, "\n   Emission Current (Required)     (uA) = %9.3lf",
               1.e6*lmis.cur);
      fprintf( par_file, "\n   LMIS Coefficient           (A/cm**2) = %11.3e\n\n",
               1.e-4*lmis.coef);
    }

    fprintf( par_file, "\nEmission_edge_definition                = %12.3lf\n\n",
             param.pedge);
  }

  fprintf( par_file, "Energy Spread                      (eV) = %13.4lf\n\n",
           param.dv);

  if ( param.eps0 == 0.0)
  fprintf( par_file, "Relativistic Effect                     =       OFF\n\n");
  else
  fprintf( par_file, "Relativistic Effect                     =       ON\n\n");

  if ( param.lp == 'l')
  fprintf( par_file, "Space Charge Effect                     =       OFF\n\n");
  else
  {
    fprintf( par_file, "Space Charge Effect                     =       ON\n");

    fprintf( par_file, "   Number of Rays (Used)                = %8ld\n",
             ray.lti);
    fprintf( par_file, "   Time Step Factor                     = %12.3lf\n\n",
             param.dt);
  }

  if ( param.el == 1)
  {
    if ( param.units == 'm')
      fprintf( par_file, "Entrance Plane                     (mm) = %12.3lf\n\n",
               1.e3*ray.zent);
    else
      fprintf( par_file, "Entrance Plane                     (um) = %12.3lf\n\n",
               1.e6*ray.zent);
  }

  if ( param.units == 'm')
    fprintf( par_file, "Exit Plane                         (mm) = %12.3lf\n\n",
             1.e3*ray.zexit);
  else
    fprintf( par_file, "Exit Plane                         (um) = %12.3lf\n\n",
             1.e6*ray.zexit);

  if ( param.m)
  {
    fprintf( par_file,"Magnetic Lens\n\n");

    if ( param.units == 'm')
      fprintf( par_file, "   Position                        (mm) = %12.3lf\n",
               1.e3*mag.zml);
    else
      fprintf( par_file, "   Position                        (um) = %12.3lf\n",
               1.e6*mag.zml);

    fprintf( par_file,"   Excitation                      (AT) = %12.3lf\n\n",
             mag.at);
  }

  // write out computed results

  if ( param.el == 0)
  {
    fprintf( par_file, "\nComputed Results:\n-----------------\n\n");

    // if Emission current == 0, write a signal

    fprintf( par_file,"\n");
    if ( ray.icutoff == 1)
      fprintf( par_file,"Emission current = 0\n");

    else
    {
      // write emission current

      if ( param.sym)
      {
        if ( cathode.cur < 1.e-8)
        fprintf( par_file, "Total Emission Current             (pA) = %15.6lf\n\n",
                 1.e12*cathode.cur);
        else  if ( cathode.cur > 1.e-2)
        fprintf( par_file, "Total Emission Current              (A) = %15.6lf\n\n",
                 cathode.cur);
        else
        fprintf( par_file, "Total Emission Current             (uA) = %15.6lf\n\n",
                 1.e6*cathode.cur);
      }
      else
      {
        if ( cathode.cur < 1.e-8)
        fprintf( par_file, "Total Emission Current           (pA/M) = %15.6lf\n\n",
                 2.e12*cathode.cur);
        else  if ( cathode.cur > 1.e-2)
        fprintf( par_file, "Total Emission Current            (A/M) = %15.6lf\n\n",
                 2.*cathode.cur);
        else
        fprintf( par_file, "Total Emission Current           (uA/M) = %15.6lf\n\n",
                 2.e6*cathode.cur);
      }

      // write emission area

      set_emission_edge( param.pedge);
      arc_length_min = cathode.arc[cathode.icd];
      arc_length_max = cathode.arc[cathode.ic0];

      if ( arc_length_min > 1.e-3)
      fprintf( par_file, "Minimum Emission arc length        (mm) = %15.6lf\n",
               1.e3*arc_length_min);
      else if ( arc_length_min < 1.e-6)
      fprintf( par_file, "Minimum Emission arc length        (nm) = %15.6lf\n",
               1.e9*arc_length_min);
      else
      fprintf( par_file, "Minimum Emission arc length        (um) = %15.6lf\n",
               1.e6*arc_length_min);

      if ( fabs(cathode.zedge_min) > 1.e-3)
      fprintf( par_file, "              Z-Coordinates        (mm) = %15.6lf\n",
               1.e3*cathode.zedge_min);
      else  if ( fabs(cathode.zedge_min) < 1.e-6)
      fprintf( par_file, "              Z-Coordinates        (nm) = %15.6lf\n",
               1.e9*cathode.zedge_min);
      else
      fprintf( par_file, "              Z-Coordinates        (um) = %15.6lf\n",
               1.e6*cathode.zedge_min);

      if ( cathode.redge_min > 1.e-3)
      fprintf( par_file, "              R-Coordinates        (mm) = %15.6lf\n\n",
               1.e3*cathode.redge_min);
      else if ( cathode.redge_min < 1.e-6)
      fprintf( par_file, "              R-Coordinates        (nm) = %15.6lf\n\n",
               1.e9*cathode.redge_min);
      else
      fprintf( par_file, "              R-Coordinates        (um) = %15.6lf\n\n",
               1.e6*cathode.redge_min);

      if ( arc_length_max > 1.e-3)
      fprintf( par_file, "Maximum Emission arc length        (mm) = %15.6lf\n",
               1.e3*arc_length_max);
      else if ( arc_length_max < 1.e-6)
      fprintf( par_file, "Maximum Emission arc length        (nm) = %15.6lf\n",
               1.e9*arc_length_max);
      else
      fprintf( par_file, "Maximum Emission arc length        (um) = %15.6lf\n",
               1.e6*arc_length_max);

      if ( fabs(cathode.zedge) > 1.e-3)
      fprintf( par_file, "              Z-Coordinates        (mm) = %15.6lf\n",
               1.e3*cathode.zedge);
      else  if ( fabs(cathode.zedge) < 1.e-6)
      fprintf( par_file, "              Z-Coordinates        (nm) = %15.6lf\n",
               1.e9*cathode.zedge);
      else
      fprintf( par_file, "              Z-Coordinates        (um) = %15.6lf\n",
               1.e6*cathode.zedge);

      if ( cathode.redge > 1.e-3)
      fprintf( par_file, "              R-Coordinates        (mm) = %15.6lf\n\n",
               1.e3*cathode.redge);
      else if ( cathode.redge < 1.e-6)
      fprintf( par_file, "              R-Coordinates        (nm) = %15.6lf\n\n",
               1.e9*cathode.redge);
      else
      fprintf( par_file, "              R-Coordinates        (um) = %15.6lf\n\n",
               1.e6*cathode.redge);

      // write out computing errors of current and envelope

      if ( param.lp != 'l')
      {
        fprintf( par_file, "\nConvergence Errors:\n\n");
        fprintf( par_file, "Error of Current                        = %9.3lf %%\n",
                 100.0*cathode.err_cur);
        fprintf( par_file, "Error of Envelope                       = %9.3lf %%\n",
                 100.0*ray.err_ren);
      }
    }
  }
  else
  if ( param.lp != 'l')
    {
      fprintf( par_file, "\nConvergence Errors:\n\n");
      fprintf( par_file, "Error of Envelope                       = %9.3lf %%\n",
               100.0*ray.err_ren);
    }

  // write out cathode emission current density distribution

  if ( param.joutput)
  {
    fprintf( par_file, "\n\nCathode Current Density Distribution:\n\n");

    if ( arc_length_max > 1.e-3)
    {
      fprintf( par_file, "  Arc Length      Radius   J_cathode  Radial   R-Portion\n");
      fprintf( par_file, "        (mm)        (mm)   (A/cm**2)    Mesh     in Mesh\n\n");
    }
    else if ( arc_length_max < 1.e-6)
    {
      fprintf( par_file, "  Arc Length      Radius   J_cathode  Radial   R-Portion\n");
      fprintf( par_file, "        (nm)        (nm)   (A/cm**2)    Mesh     in Mesh\n\n");
    }
    else
    {
      fprintf( par_file, "  Arc Length      Radius   J_cathode  Radial   R-Portion\n");
      fprintf( par_file, "        (um)        (um)   (A/cm**2)    Mesh     in Mesh\n\n");
    }

    cathode.cj[cathode.icd] = cathode.cj[cathode.icd-1];
    for ( i = cathode.icd; i >= cathode.ic0; --i)
    {
      cj0  = cathode.cj[i];
      if ( cj0 < 0.0)  cj0 = 0.0;

      arc0 = cathode.arc[i];
      rc0  = cathode.rc[i];

      if ( arc_length_max > 1.e-3)
      {
        if ( cj0 < 1.e6)
        fprintf( par_file, " %11.6f %11.6f %11.6f  %6d  %10.6f\n",
                 1.e3*arc0, 1.e3*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
        else
        fprintf( par_file, " %11.6f %11.6f %11.3f  %6d  %10.6f\n",
                 1.e3*arc0, 1.e3*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
      }
      else if ( arc_length_max < 1.e-6)
      {
        if ( cj0 < 1.e6)
        fprintf( par_file, " %11.6f %11.6f %11.6f  %6d  %10.6f\n",
                 1.e9*arc0, 1.e9*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
        else
        fprintf( par_file, " %11.6f %11.6f %11.3f  %6d  %10.6f\n",
                 1.e9*arc0, 1.e9*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
      }
      else
      {
        if ( cj0 < 1.e6)
        fprintf( par_file, " %11.6f %11.6f %11.6f  %6d  %10.6f\n",
                 1.e6*arc0, 1.e6*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
        else
        fprintf( par_file, " %11.6f %11.6f %11.3f  %6d  %10.6f\n",
                 1.e6*arc0, 1.e6*rc0, 1.e-4*cj0, cathode.iqc[i], cathode.vqc[i]);
      }
    }
  }
}


// **********************************************************************
// **********************************************************************


void write_out_trajectories_at_exit_plane()

{
  int l;

  // write out titles and headings on fcs_file

  fputs( title.titlee, fcs_file);

  if ( param.m == 1)  fputs( title.titlem, fcs_file);
  else fprintf( fcs_file, "\n");
  fprintf( fcs_file, "\n");

  if ( param.units == 'm')
    fprintf( fcs_file, "Exit Plane                (mm) = %16.6lf\n\n",
             1.e3*ray.zexit);
  else
    fprintf( fcs_file, "Exit Plane                (um) = %16.6lf\n\n",
             1.e6*ray.zexit);

  fprintf( fcs_file, "Beam Energy at Exit Plane (eV) = %16.6lf\n\n",
    ele.v[ele.ip*ele.jp]-ele.vcat);
  
  fprintf( fcs_file, "Energy Spread             (eV) = %16.6lf\n\n", param.dv);
  
  fprintf( fcs_file, "\nComputed Trajectory Data at exit plane :\n\n");

  if ( param.units == 'm')
    fprintf( fcs_file,
    "\n  Current (A)      Xexit (mm)      Yexit (mm)          Xslope          Yslope\n\n");
  else
    fprintf( fcs_file,
    "\n  Current (A)      Xexit (um)      Yexit (um)          Xslope          Yslope\n\n");

  if ( param.m == 0)
  {
    ray.sig[2] = 0.0;
    ray.sig[4] = 0.0;
  }
  if ( param.units == 'm')
    fprintf( fcs_file, "  Thermal Ray%16.8e%16.8e%16.8e%16.8e\n",
             1.e3*ray.sig[1], 1.e3*ray.sig[2], ray.sig[3], ray.sig[4]);
  else
    fprintf( fcs_file, "  Thermal Ray%16.8e%16.8e%16.8e%16.8e\n",
             1.e6*ray.sig[1], 1.e6*ray.sig[2], ray.sig[3], ray.sig[4]);

  fprintf( fcs_file, "\n");

  for (l = 1; l <= ray.lexit; ++l)
  if ( ray.kexit[l])
  {
    if ( param.m == 0)
    {
      ray.out[2][l] = 0.0;
      ray.out[4][l] = 0.0;
    }
    if ( param.units == 'm')
      fprintf( fcs_file, "%13.5e%16.8e%16.8e%16.8e%16.8e\n",
               ray.ci[l], 1.e3*ray.out[1][l], 1.e3*ray.out[2][l],
               ray.out[3][l], ray.out[4][l]);
    else
      fprintf( fcs_file, "%13.5e%16.8e%16.8e%16.8e%16.8e\n",
               ray.ci[l], 1.e3*ray.out[1][l], 1.e3*ray.out[2][l],
               ray.out[3][l], ray.out[4][l]);
  }

  fprintf( fcs_file, "\n");
}


// **********************************************************************
// **********************************************************************


void write_out_potentials()

{
  int jm, i, j, k, ja, jb, jc;

  // write title and headings on pot_file

  fputs( title.titlee, pot_file);
  fprintf( pot_file, " \n");
  fprintf( pot_file, " Computed potentials at each mesh point\n\n");

  // set jm = the first integer equal to or greater than ele.jp
  //          which is an exact multiple of 5

  jm = ((ele.jp+4)/5)*5;

  // loop for writing out values of ele.v in groups of 5

  for (jc = 5; jc <= jm; jc += 5)
  {
    ja = jc - 4;
    jb = ( jc > ele.jp) ? ele.jp : jc;

    // write values from ja to jb

    fprintf( pot_file, "     ");
    for (j = ja; j <= jb; ++j)
    fprintf( pot_file, "%20ld", j);
    fprintf( pot_file, "\n");

    // loop for each mesh point in the radial direction i
    // and write values of ele.v

    for (i = 1; i <= ele.ip; ++i)
    {
      fprintf( pot_file, "%5ld",i);
      for (j = ja; j <=jb; ++j)
      {
        k = (j-1)*ele.ip + i;
        fprintf( pot_file, "%20.11e", ele.v[k]);
      }
      fprintf( pot_file, "\n");
    }
    fprintf( pot_file, "\n");
  }
  fprintf( pot_file, "\n");
}
