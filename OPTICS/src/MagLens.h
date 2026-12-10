//---------------------------------------------------------------------------
#ifndef MagLensH
#define MagLensH

class MagLens {

    public:

        MagLens();
        ~MagLens();

        void    Read_Mag_Lens_Data(int i, String line);
        void    Read_B(int i);
        void    Set_Field_Range_Of_Mag_Lens(double* z1, double* z2);
        void    Set_B_To_Position(double z0[], double b0[]);

        String  Get_FileName();
        String  Get_Title();
        double  Get_zlb();
        double  Get_amlb_ini();
        double  Get_amlb();
        double  Get_scalb();
        double  Get_mratio();
        String  Get_mlink();
        int     Get_ntlb();
        int     Get_nb();
        double  Get_ex();

        void    Set_FileName(String fname);
        void    Set_zlb(double zp);
        void    Set_amlb(double am);
        void    Set_scalb(double sb);
        void    Set_ntlb(int ntb);
        void    Set_mlink(String mlink_name);
        void    Set_mratio(double ma);

    private:

        String  FileName, Title, mlink;
        double  zlb, amlb, amlb_ini, scalb, ex, mratio;
        int     ntlb;

        double* zb;
        double* b;
        int     nb;
};
//---------------------------------------------------------------------------
#endif

