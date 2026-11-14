#include "WFGUI.h"
#include <chrono>

/////////////////////////////// ///////////////////////////////////////////////////////
Carriers::Carriers() {
	x=0;
	y=0;
	inside=-1;
	vx=0;
	vy=0;
	charge=0;
	leftovergain=0;
	etheta = 0;	// lorentz angle of electrons
	htheta = 0;	// lorentz angle of holes
	egain = 0;		//if electron is a gain electron or not true=gain false=no gain
	Ingainlayer = 0;

}
////////////////////////////////// ////////////////////////////////////////////////////
void Carriers::Setx(double valx) {
	x=valx;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::Sety(double valy) {
	y=valy;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::Setinside(int val) {
	inside=val;
}
//////////////////////////////////////////////////////////////////////////////////////
int Carriers::Getinside() {
	return inside;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::Getx() {
	return x;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::Gety() {
	return y;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::Setetheta(double angle) {
	etheta=angle;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::Seththeta(double angle) {
	htheta=angle;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::Getetheta() {
	return etheta;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::Geththeta() {
	return htheta;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetGainPart(bool gain) {
	egain=gain;
}
//////////////////////////////////////////////////////////////////////////////////////
bool Carriers::GetGainPart() {
	return egain;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetVx(double velx){
	vx=velx;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetVy(double vely){
	vy=vely;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::GetVx(){
	return vx;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::GetVy(){
	return vy;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetCharge(int valcharge){
	charge=valcharge;
}
//////////////////////////////////////////////////////////////////////////////////////
int Carriers::GetCharge(){
	return charge;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetLeftovergain(double vallog=0){
	leftovergain=vallog;
}
//////////////////////////////////////////////////////////////////////////////////////
double Carriers::GetLeftovergain(){
  return leftovergain;
}
//////////////////////////////////////////////////////////////////////////////////////
void Carriers::SetIngainlayer(int Ingain=0){
  Ingainlayer=Ingain;
}
//////////////////////////////////////////////////////////////////////////////////////
int Carriers::GetIngainlayer(){
  return Ingainlayer;
}
//////////////////////////////////////////////////////////////////////////////////////
double Vsat_e(double Temp, int DType){

  float vs = 0;
  if( DType == 0)
    {

      // Canali IEEE ED-22 (1975) 1045
      //velocity saturation model according to Sentaurus Device
      double vsoe = 1.07e7*0.01;  // [m/s]
      double vse = 0.87;
//       double C=0.8;
//       double I=600;
      vs=vsoe*(pow((300/Temp),vse));
    }
  else if( DType == 1)
    {
      vs=VESAT_D_300;
    }
  else if( DType == 2)
    {
      vs=VESAT_SIC_300;
    }

return vs;
}
//////////////////////////////////////////////////////////////////////////////////////
double Vsat_h(double Temp, int DType){

  float vs = 0 ;
  if( DType == 0)
    {
      // Canali IEEE ED-22 (1975) 1045
      double vsoh = 8.37e6*0.01;
      double vsh = 0.52;
//       double C=0.8;
//       double I=600;
//       vs= vso/(1+C*exp(Temp/I))*VHSAT_300/VESAT_300;
      vs=vsoh*(pow((300/Temp),vsh));
    }
  else if ( DType == 1)
    {
      vs=VHSAT_D_300;
    }
  else if ( DType == 2)
    {
      vs=VHSAT_SIC_300;
    }
return vs ;
}
//////////////////////////////////////////////////////////////////////////////////////
double Mu_e(double Temp, int DType, double Fluence){


  double mu_ratio = min(1., 0.3500/pow(Fluence/1E15,0.46)/(MU_E_300+MU_H_300));

  // cout << "Sum of mobility vs fluence = " << 0.3500/pow(Fluence/1E15,0.46) << " [m2/(V*s)]" << endl;
  // cout << "Sum of mobility = " << MU_E_300+MU_H_300<< " [m2/(V*s)]" << endl;

  if(mu_ratio<1)
    {
      cout << "Electron/holes mobility reduced due to fluence by = " << mu_ratio << endl;
    }

  // from I. Mandi et al 2020 JINST 15 P11018 ";


  double tune = 1;
  double mu = 0;
  if( DType == 0)
    {
       mu = MU_E_300*pow(Temp, -2.5)/pow(300, -2.5); //Sentaurus
    }
  else if (  DType == 1)
    {
      mu = tune*MU_E_D_300;
    }
  else if (  DType == 2)
    {
      mu = MU_E_SIC_300*pow(Temp, -2.5)/pow(300, -2.5); // check! Sentaurus
    }

  return mu*mu_ratio; ;
}
//////////////////////////////////////////////////////////////////////////////////////
double Mu_h(double Temp, int DType, double Fluence){


  double mu_ratio = min(1., 0.3500/pow(Fluence/1E15,0.46)/(MU_E_300+MU_H_300));
  double tune = 1;
  double mu = 0;
  if( DType == 0)
    {
          mu = MU_H_300*pow(Temp, -2.2)/pow(300, -2.2); //Sentaurus
	  // els    mu = MU_H_300;
    }
  else if ( DType == 1)
    {
      mu = tune*MU_H_D_300;
    }
  else if ( DType == 2)
    {
          mu = MU_H_SIC_300*pow(Temp, -2.2)/pow(300, -2.2); //Sentaurus
    }
  return mu*mu_ratio;
}

//////////////////////////////////////////////////////////////////////////////////////
void CreateCharges(Potentials &pot, std::vector<Carriers>& carriers, int hit, void* wfgui)   // crea cariche con MIP
{


  //  cout << "Choosing Incidente particle " << endl;

  WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
  //  cout << "Detector Type = " << gui->CallGetDetType()<< endl;
  // (Geant_Vin.root is no longer used here: the energy deposition comes from
  // get_energy_deposition(). The old TFile gate silently skipped the whole
  // charge creation when the file was missing.)
  int TotPairs = 0;
  int NTotPairs = 0;


  // Arrays sized dynamically from detector path length (max angle 45 deg => 1/cos(45)~1.42, use 1.5 for safety)
  int arrayMaxSize = (int)(pot.GetYMAX()*pot.GetBinSizey()*1.5) + 100;
  std::vector<int> PairsPer5Micron(arrayMaxSize, 0);
  std::vector<int> NPairsPer5Micron(arrayMaxSize, 0);
  std::vector<int> NPairsDeltaMicron(arrayMaxSize, 0);
  std::vector<int> xshift(arrayMaxSize, 0);
  double Rotation = 0.0;

  int ll = 0;
  //  int SumPairs=0;
  //  int SumSteps=0;
  int mm = 0;
  //  float LastBinRescale = 1;

  double LanConst = 0;
  double LConst = 0;
  double d = pot.GetYMAX()*pot.GetBinSizey()/cos(TMath::Pi()/180*gui->GetAngle());
  // double LRedu = 1;
  // double skewness = 0.000;// (50.- d)/(6.*d);

  int DistHisto = 1; //DO NOT CHANGE sampling step to build the energy deposition 1 um

  // int Spread = 0;// 8 ;// half of the signal spread
  // int InfSpread = 0;// half of the signal spread
  // int SupSpread = 0;// half of the signal spread

  double  MPV = 1000*(0.027*log(d)+0.126)/3.6; //keV/micron ==> log base "e"
  double  FWHM = 0.31*pow(d,-0.19)*1000/3.6; // this is the FWHM keV/micron, 4 times the sigma parameter in root.
  double DA = FWHM/4.;

  //  double   mpvL = MPV*0.38; // parameter to fit the data with one rnd/micron
  double   mpvL= (0.027*log(5)+0.126)*1000/3.6; //keV/micro n ==> log base "e"
  mpvL = mpvL/(log(5));// *(0.88+0.0008*d);
  // double  sigmaL = 0.31*pow(d,-0.19)/4.*1000/3.6;; // this is the sigma parameter in root in pair/micron.
  //  double sigmaG = 18.0;

  int ActualPairs = 0;
  int Pcount = 0;

  // Initialize random number generator
  std::random_device rd;  // Non-deterministic seed
  std::mt19937 rng(rd()); // Mersenne Twister engine seeded with rd()

  std::uniform_int_distribution<> distrib(0, 100);
  std::uniform_real_distribution<> dist_unit_unif(0.0, 1.0);
  TRandom3 Lan;
  TDatime *time;		// current time

  time = new TDatime();
  Lan.SetSeed(time->TDatime::GetTime());
  delete time;

  //  float  random_number = 0;;// = distrib(rng)/100.;
  //  cout << " random number = " << random_number << endl;

  // if (d>50) LRedu = 1.-0.0003*d;

  //  bool ConstQFlag = 0; // flag to fix the total charge at (75 pairs per micron)*d
  // bool UniformQFlag = 0; //flag to have a uniform charge distribution of 75 pairs per micron



  bool ConstQFlag = gui->GetConstQFlag(); // flag to fix the total charge at (75 pairs per micron)*d
  bool UniformQFlag = gui->GetUniformQFlag(); //flag to have a uniform charge distribution of 75 pairs per micron
  bool UserUniformQFlag = gui->GetUserUniformQFlag(); //flag to have a uniform charge distribution user defined
  bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0; //flag to have a uniform charge distribution of 75 pairs per micron
  int Precision = gui->GetPrecision();
  cout << "Tracking 1 e/h pair for every " << Precision << " pairs" << endl;

  float NormConstFlag = 1.;


  gui->GetEllipse()->SetFillStyle(0);

  if (!gui->GetLess2DPlot())
    {
      pot.DriftPal();
      gui->Getcanvasp()->cd();
      gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event

      gui->DrawStrips();
    }
      double angle=0;
      //if (gui->GetAngle()==0) angle =0;
      if ( gui->GetAngle()<45)
	{
	  angle =gui->GetAngle()*(TMath::Pi()/180);
	  if (gui->GetBatchRandomOn())  angle =gui->GetAngle()*(TMath::Pi()/180*gRandom->Gaus());
	}
      else if (gui->GetAngle()>=45)
	{
	  cout<<"Angle set at = 45 deg"<<endl;
	  angle=45*(TMath::Pi()/180);
	}
      cout<<"Incidente Angle = "<< gui->GetAngle() << " Degrees " << endl;


      if (angle == TMath::Pi()/2) angle = 1.5;
      float Path = pot.GetYMAX()*pot.GetBinSizey()/cos(angle);
      //  float EPair = 0;
      float AvPair = 0;

	{


	  if( gui->CallGetDetType() == 0 ||  gui->CallGetDetType() == 2)
	    {
	      //  EDist =  (TH1F*)Myf.Get("Silicon_Vin");
	      //   EPair = 3.6;
	      AvPair = gui->GetChargeEntry();
	      //LaserPairsPerMicron;
	    }
	  else
	    {
	      //	      EDist =  (TH1F*)Myf.Get("Diamond_Vin");
	      // EPair = 13.6;
	      AvPair = 36;
	    }


	  if (!UserUniformQFlag && !ConstQFlag && !UniformQFlag && CoutFlag)  cout << "MIP non-uniform charge deposition and Landau amplitude " << endl;
	  if (!UserUniformQFlag && ConstQFlag  && !UniformQFlag && CoutFlag)
	    {
	      cout << "MIP non-uniform charge deposition and Fixed amplitude " << endl;
	      cout << "Landau MPV = " << MPV << " e/h per micron" << endl;
	    }
	  if (!UserUniformQFlag && ConstQFlag  &&  UniformQFlag && CoutFlag)   cout << "MIP uniform charge deposition " << endl;
	  if ( UserUniformQFlag && CoutFlag)   cout << "MIP uniform charge deposition with User Charge = " << gui->GetChargeEntry() << " pairs/micron" << endl;

	  if (gui->GetBatchOn()==false) {
	    gui->GetEnhist()->Reset();
	    gui->GetMeasEnhist()->Reset();
	  }


      if (!ConstQFlag && !UniformQFlag)
	{
	  NormConstFlag = 1;
	  cout << "# of particles/[um] in a sensor of thickness " << d << " [um]   MPV  = " << MPV << ",  Sigma = "  << DA << endl;
	}

      //while( TotPairs/d < 2.*MPV )
      // while(TotPairs/d < 1.25*MPV  || TotPairs/d > 2.*MPV )
      // while(TotPairs/d < 0.75*MPV  || TotPairs/d > 1.25*MPV )
      //   while(TotPairs/d < 10  || TotPairs/d > 0.75*MPV )
      	{
	  for (int il = 0; il<(int)d+1 && il<arrayMaxSize; il++)
	    {
	      NPairsPer5Micron[il] = 0;
	      PairsPer5Micron[il] = 0;
	      xshift[il] = 0;
	      NPairsDeltaMicron[il] = 0;  // was NPairsDeltaMicron[0]=0 (bug: only reset index 0)
	    }

	  for (int PartNum = 0;PartNum< gui->GetNumberP();PartNum++) // loop on the number  of particles
	    {
	      ll=0;
	      NTotPairs = 0;
	      TotPairs = 0;

	      for (int il = DistHisto/2; il<=Path-DistHisto/2; il+=DistHisto)
		{
		  if (!UniformQFlag)  // Landau non uniform
		    {

		      LConst = 0;
		      // while(LConst< 10  || LConst > 0.75*MPV5um )

		      //they are particles, not energy deposition
		      double T;
		      T = get_energy_deposition(Path, rng, dist_unit_unif);

		      //	LConst = Lan.Landau(mpvL, sigmaL);
		      // set limit to 100 keV max energy per hit
		      //	while(LConst <1 || LConst >mpvL*d*10) //Avoid unphysical number of eh pairs
		      while(T <1 || T >500000)
			{
			  cout << "Energy deposition out of range" << endl;
			  T = get_energy_deposition(Path, rng, dist_unit_unif);
			}


		      double R = 0.04 * std::pow(T / 1000.0, 1.75); // Range in um
		      LConst  = T/IONENERGYSI;
		      LanConst = (LConst);


		      if (R > 2) { // Solo per range > 2 um usiamo il range

			const double n_inv = 1.0 / 1.75;

			// double R_initial_pow = std::pow(R, n_inv);
			double energy_deposited_so_far = 0.0;

			int N_slices_delta = std::min<double>(R+1, Path-ll);


			// Calcolo normalizzazione per decadimento esponenziale
			// double sum_weights = 0;
			//		for (int k = 0; k < N_slices_delta; ++k) sum_weights += std::exp(-k / R);

			for (int k = 0; k < N_slices_delta; ++k) {

			  // double dist_start = static_cast<double>(k);
			  double dist_end   = min(R, static_cast<double>(k + 1));
			  // Energy at the end of this slice: E(dist) = E0 * ((R - dist)/R)^(1/n)
			  double energy_remaining_at_end = T * std::pow((R - dist_end) / R, n_inv);

			  // Slice deposition is (Energy at start of slice) - (Energy at end of slice)
			  double  energy_k = (T - energy_deposited_so_far) - energy_remaining_at_end;
			  energy_deposited_so_far += energy_k;
			  int target_slice = ll + k;
			  xshift[target_slice] = 2*k;

			  if (target_slice < Path) {
			    //			    NPairsPer5Micron[target_slice] += energy_k/IONENERGYSI;
			    NPairsDeltaMicron[target_slice] += energy_k/IONENERGYSI;
			    //	    cout << " adding particles " <<  energy_k/IONENERGYSI << " to slide " << target_slice << " shifting by " << xshift[target_slice] <<  " Energy deposited so far: " << energy_deposited_so_far << endl;
			  }

			}
			cout << "Delta ray of energy " << T << " ev with range = " << R << " [um] " <<  " with " <<  Path-ll  << " um to the edge; Fraction of energy deposited = " <<  energy_deposited_so_far/T << endl;
		      }
		      else
			{
			  // Sotto i 2 um l'energia è considerata locale
			  NPairsPer5Micron[ll] += T/IONENERGYSI;
			}

		      ll++;
		      NTotPairs += LanConst;

		    }
		  else
		    {
		      if (ConstQFlag && ! UserUniformQFlag)
			{
			  if (il == 0)  cout << "e/h pair per micron = " << AvPair << endl;
			  for (int kk =0; kk<=DistHisto-1; kk++)
			    {
			      if (ll < Path)
				{
				  NPairsPer5Micron[ll] =   AvPair;
				  NTotPairs += NPairsPer5Micron[ll];
				  ll++;
				}
			    }

			}
		      else if (UserUniformQFlag)  // Laser
			{
			  if (il == 0)  cout << "Laser e/h pair per micron = " << AvPair << endl;
			  for (int kk =0; kk<DistHisto; kk++)
			    {
			      if (ll < Path)
				{
				  NPairsPer5Micron[ll] = AvPair*1.*exp((-1.*ll)/Laser1024Range);
				  NTotPairs += NPairsPer5Micron[ll];
				  ll++;
				}
			    }

			}
		    }

		  //    if (il+DistHisto>Path)
		  //	{
		  //	  LastBinRescale = (1.-(double((il+DistHisto*cos(angle)-Path))/double(DistHisto*cos(angle))));
		  //	  NPairsPer5Micron[ll] *= LastBinRescale;
		  // cout << "Last bin rescaled by = " <<  LastBinRescale << endl;
		  //	}
		  //	      if (!ConstQFlag ) cout <<  " ll = " << ll << " " << PairsPer5Micron[ll]<< ", " ;

		  //	      NTotPairs += NPairsPer5Micron[ll] ;
		  //  ll++;
		} // end of deposition




	      if (ConstQFlag && !UniformQFlag) //
		{
		  NormConstFlag = float (AvPair*pot.GetYMAX()*pot.GetBinSizey()/cos(TMath::Pi()/180*gui->GetAngle()) )/float(NTotPairs); //renormalization constant
		}




	      //  cout << "Landau normalization factor = " << NormConstFlag << endl;
	      //	  NormConstFlag = 1;
	      for (mm = 0; mm<ll; mm++)
		{
		  PairsPer5Micron[mm] += (NPairsPer5Micron[mm]+NPairsDeltaMicron[mm])*NormConstFlag;
		  NPairsPer5Micron[mm] = 0;  // reset to 0 the N particle per micron
		}

	    } // end # of particles

	  for (mm = 0; mm<ll; mm++)
	    {
	      float sum=0;
	      int count = 0;
	      sum = PairsPer5Micron[mm];
	      count ++;
	      if (mm>0)
		{
		  sum+=PairsPer5Micron[mm-1];
		  count ++;
		}
	      if (mm<ll-1)  // was mm>ll-1 (backwards: never true, neighbour smoothing was disabled)
		{
		  sum+=PairsPer5Micron[mm+1];
		  count++;
		}
	      PairsPer5Micron[mm] = sum/count;

	      TotPairs +=PairsPer5Micron[mm]; // this is the sum of all pairs.
	    }


	  cout << "Charged deposited on a path of = " << d << " micron " << " Average e-h pairs /micron = " <<  TotPairs/ll << endl;

	} // while loop


	//      SumPairs = 0;

      gui->SetNumPairs(TotPairs);

      // TotPairs  *= 1./Precision;


      int HMax = 0;
      int HMin = 50000;


      carriers.clear();
      //   cout <<  "Size = " << carriers.size() << endl;
      DistHisto = 1;
      // loop over each PairsPer5Micron[mm]
      for (mm = 0; mm<ll; mm++)
	{


	  float ypos = 0;
	  float Elypos = 10;
	  float xangle = 0;
	  if (mm != ll-1 && gui->GetBatchOn()==false && gui->GetParticleType() != 4 && gui->GetParticleType() != 5)
	    gui->GetEnhist()->Fill(PairsPer5Micron[mm]/DistHisto);
	  if ( PairsPer5Micron[mm] > HMax)
	    {
	      HMax = PairsPer5Micron[mm];
	    }

	  if ( PairsPer5Micron[mm] < HMin)
	    {
	      HMin = PairsPer5Micron[mm];
	    }


	  //generate carriers

	  for (int i=0; i<PairsPer5Micron[mm]; i++)
	    {
	      Pcount++;
	      if (Pcount % Precision != 0) continue;
	      ActualPairs++;
	      ypos = mm*DistHisto*cos(angle)+distrib(rng)/100.*DistHisto;//+((i-SumSt eps)/double(PairsPer5Micron[mm]))*double(DistHisto*cos(angle));
	      xangle= hit+gRandom->Gaus(0,1) - ypos*tan(angle);

	      if (ypos>=pot.GetYMAX()*pot.GetBinSizey()-ELECTRODE_DEPTH || ypos < ELECTRODE_DEPTH) continue; //remove particles at the very edges

	      Elypos =  ypos-DistHisto/2.;



	      // super-electrons

	      carriers.emplace_back(Carriers());
	      carriers[carriers.size()-1].Setx(xangle);
	      carriers[carriers.size()-1].Sety(ypos);
	      carriers[carriers.size()-1].SetCharge(-1);
	      carriers[carriers.size()-1].Setinside(1);    // yes
	      carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!


	      carriers.emplace_back(Carriers());
	      carriers[carriers.size()-1].Setx(xangle);
	      carriers[carriers.size()-1].Sety(ypos);
	      carriers[carriers.size()-1].SetCharge(1);
	      carriers[carriers.size()-1].Setinside(1);    // yes
	      carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole


	    }

	  //draw ellipses

	  //  cout << "Total number of e-h pairs created = " << SumPairs*Precision << endl;

	  if (!gui->GetLess2DPlot())  gui->Getcanvasp()->cd();
	  //	  cout << "Calculating Ellipses " << mm << endl;

	  double eradius= 2*(PairsPer5Micron[mm]-NPairsDeltaMicron[mm])*0.003/(0.5*gui->GetNumberP());



	  if (!gui->GetLess2DPlot())
	    gui->GetEllipse()->DrawEllipse(xangle,Elypos,eradius/2.,eradius,0.,360.,Rotation);

	  if(NPairsDeltaMicron[mm]>0){
	    double eradius= 2*NPairsDeltaMicron[mm]*0.003/(0.5*gui->GetNumberP());
	    Rotation = 0;
	    if (xshift[mm]>0)
	      {
		Rotation = xshift[mm];
		xangle += xshift[mm];
	      //	      cout << " xangle = "<< xangle << endl;
	    }

	  if (!gui->GetLess2DPlot())
	    gui->GetEllipse()->DrawEllipse(xangle,Elypos,eradius/2.,eradius,0.,360.,Rotation);


	  }
	  //   e->Draw("same");

	}

      if (gui->GetBatchOn() == false)  gui->GetEnhist()->GetXaxis()->SetRangeUser(0.,  HMax*1.5);
      //      cout << "Updating Canvas " << endl;
      if( !gui->GetLess2DPlot()) gui->Getcanvasp()->Update();

	}


      if (ActualPairs > 0)
	cout << "Created pairs = " << ActualPairs << " out of a pool of "  << Pcount << " Actual Precision = " << (float) 1.*Pcount/ActualPairs << endl;
      else
	cout << "WARNING: no e-h pairs created (pool = " << Pcount << ")" << endl;

      // if ( CoutFlag)
      //      cout << "Total number of e-h pairs generated = " << carriers.size()/2 << endl;
      pot.Setmipcharge(carriers.size()/2);


}

//////////////////////////////////////////////////////////////////////////////////////
void CreateChargesAlphaTop(Potentials &pot, std::vector<Carriers>& carriers, int hit, void* wfgui)   // crea coppie eh da particelle alfa
{     // create electrons and holes, evenly distributed

  WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
  bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0;

  carriers.clear(); // do not accumulate carriers from previous events (batch mode)

  TEllipse *ellipse = new TEllipse();
  ellipse->SetFillStyle(0);


  double angle=0;
  if ( gui->GetAngle()<85) angle =gui->GetAngle()*(TMath::Pi()/180);
  else if (gui->GetAngle()>=85)
  {
      cout<<"Maximum angle = 45 deg"<<endl;
      angle=45*(TMath::Pi()/180);
  }

  double xangle=0;
  if (!gui->GetLess2DPlot())
    {
      pot.DriftPal();
      gui->Getcanvasp()->cd();
      gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event

      gui->DrawStrips();
    }
  xangle=hit+gRandom->Gaus(0,1);
  gui->SetPrecision(gui->GetPrecision()*ALPHAPRECISION);
  double Precision = gui->GetPrecision();
  float TotPairs  = pot.Getmipcharge()/Precision;
  pot.Setmipcharge(TotPairs);
  float ypos;

  for (int i=0; i<TotPairs; i++)
    {

      ypos = (double)pot.GetYMAX()*pot.GetBinSizey()- i/((double) pot.Getmipcharge())*gui->GetAlphaRange();
      if (ypos>=pot.GetYMAX()*pot.GetBinSizey()-ELECTRODE_DEPTH || ypos < ELECTRODE_DEPTH) continue; //remove particles at the very edges
      carriers.emplace_back(Carriers());
      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle+(pot.GetYMAX()*pot.GetBinSizey()-ypos)*sin(angle)+gRandom->Gaus(0,1));
      carriers[carriers.size()-1].SetCharge(-1);
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!
      // super-holes
      carriers.emplace_back(Carriers());
      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle+(pot.GetYMAX()*pot.GetBinSizey()-ypos)*sin(angle) +gRandom->Gaus(0,1));	//posiziona la lacuna
      carriers[carriers.size()-1].SetCharge(1);
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole
    }

  if ( CoutFlag && carriers.size()>1)	cout << "Alpha range from " << carriers[1].Gety() << " to "<<carriers[carriers.size()-1].Gety()<<endl;
  if ( CoutFlag)	cout << "Alpha Energy " <<  ALPHAENERGY*1e-6 << " MeV"<<endl;




  double eradius= 2*LaserPairsPerMicron*5*0.003;

  for (int il = 0; il< gui->GetAlphaRange(); il++)
    {
      if ((int) il % 5 == 0 && 	 !gui->GetLess2DPlot() )
	{
	  gui->Getcanvasp()->cd();
	  ellipse->DrawEllipse(xangle+(il-2.5)*sin(angle), pot.GetYMAX()*pot.GetBinSizey()-il-2.5,eradius,eradius,0.,360.,0.);
	}
    }
  if (!gui->GetLess2DPlot())   cout << "Updating Canvas, Drawing Ellipses " << endl;
  if (!gui->GetLess2DPlot())   gui->Getcanvasp()->Update();
  delete ellipse;
}
//////////////////////////////////////////////////////////////////////////////////////
void CreateChargesAlphaBottom(Potentials &pot, std::vector<Carriers>& carriers, int hit, void* wfgui)   // crea coppie eh da particelle alfa
{
  WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
  bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0;

  carriers.clear(); // do not accumulate carriers from previous events (batch mode)

  TEllipse *ellipse = new TEllipse();
  ellipse->SetFillStyle(0);

  double angle=0;
    if ( gui->GetAngle()<45) angle =gui->GetAngle()*(TMath::Pi()/180);
  else if (gui->GetAngle()>=45)
  {
      cout<<"Maximum angle = 45 deg"<<endl;
      angle=45*(TMath::Pi()/180);
  }
  cout<<"Angle = "<<angle<<endl;

  double xangle=0;
  if (!gui->GetLess2DPlot())
    {
      gui->Getcanvasp()->cd();
      pot.DriftPal();
      gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event


      gui->DrawStrips();

    }
  xangle=hit+gRandom->Gaus(0,1);

  gui->SetPrecision(gui->GetPrecision()*ALPHAPRECISION);
  int Precision = gui->GetPrecision();
  float TotPairs  =pot.Getmipcharge()/Precision;
  pot.Setmipcharge(TotPairs);

  float ypos;

  for (int i=0; i<TotPairs; i++)
    {

      ypos = i/((double) pot.Getmipcharge() )*gui->GetAlphaRange();
      if (ypos>=pot.GetYMAX()*pot.GetBinSizey()-ELECTRODE_DEPTH || ypos < ELECTRODE_DEPTH) continue; //remove particles at the very edges
      carriers.emplace_back(Carriers());
      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle + ypos*sin(angle)+gRandom->Gaus(0,1)); 	//posiziona l'elettrone nella x in cui la mip colpisce il rivelatore
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetCharge(-1);
      carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!

      carriers.emplace_back(Carriers());
      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle+ypos*sin(angle)+gRandom->Gaus(0,1));	//posiziona la lacuna
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole
      carriers[carriers.size()-1].SetCharge(1);

    }

  if ( CoutFlag && carriers.size()>1)	cout << "Alpha range from " << carriers[1].Gety() << " to "<<carriers[carriers.size()-1].Gety()<<endl;
  if ( CoutFlag)	cout << "Alpha Energy " <<  ALPHAENERGY*1e-6 << " MeV"<<endl;


  double eradius= 2*LaserPairsPerMicron*5*0.003;

  for (int il = 0; il< gui->GetAlphaRange(); il++)
    {
      if ((int) il % 5 == 0 && !gui->GetLess2DPlot())
	{
	  gui->Getcanvasp()->cd();
	  ellipse->DrawEllipse(xangle+(il+2.5)*sin(angle), il+2.5,eradius,eradius,0.,360.,0.);
	}
    }
  if (!gui->GetLess2DPlot())   cout << "Updating canvas, Drawing Ellipses " << endl;
  if (!gui->GetLess2DPlot()) gui->Getcanvasp()->Update();
  delete ellipse;
}
//////////////////////////////////////////////////////////////////////////////////////
void CreateChargesLaserSide(Potentials &pot, std::vector<Carriers>& carriers, int hit, void* wfgui)   // crea cariche con Laser pulse incidente da destra (edgeTCT)
{
    WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
    //    bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0;

    carriers.clear(); // do not accumulate carriers from previous events (batch mode)

    TEllipse *ellipse = new TEllipse();
    ellipse->SetFillStyle(0);

    int arraySize = (int)(pot.GetXMAX()*pot.GetBinSizex()/5) + 10;
    std::vector<int> PairsPer5Micron(arraySize, 0);
    //  int TotPairs = 0;
    int ll = 0;
    //    int SumPairs=0;
    int SumSteps=0;
    int mm = 0;
    int HMax = 0;
    //int HMin = 50000;
    float xpos = 0;
    float ypos = 0;
    int DistHisto = 5; //The histogram has the energy deposition every 5 microns
    float Path = (pot.GetXMAX()*pot.GetBinSizex());
    if (!gui->GetLess2DPlot())
    {
        pot.DriftPal();
        gui->Getcanvasp()->cd();
        gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event
        gui->DrawStrips();
    }

      //    float ypos = hit; //initial y position is specified by user and doesn't change
    int Precision = gui->GetPrecision();

    for (int il =0; il<=Path; il+=DistHisto)
      {
	PairsPer5Micron[ll] = gui->GetChargeEntry()*5.*exp(-1.*il/Laser1024Range);
	//	TotPairs +=PairsPer5Micron[ll];
	ll++;

      }


    if( gui->GetBatchOn()==false)    gui->GetEnhist()->Reset();


    for (mm = 0; mm<ll; mm++)
      {

	if( gui->GetBatchOn()==false)
	  {
	    if (mm != ll-1) gui->GetEnhist()->Fill(PairsPer5Micron[mm]);
	    if ( PairsPer5Micron[mm] > HMax)
	      {
		HMax = PairsPer5Micron[mm];
		gui->GetEnhist()->GetXaxis()->SetRangeUser(0.,  HMax*1.5);
	      }
	  }

	PairsPer5Micron[mm] *=1./Precision;




	//	TotPairs  *=1./Precision;


	for (int i=SumSteps; i<SumSteps+PairsPer5Micron[mm]; i++)
	  //   for (int i=0; i<TotPairs; i++)
	  {

	    ypos= hit;
	    xpos = (mm)*DistHisto+((i-SumSteps)/double(PairsPer5Micron[mm]))*double(DistHisto); //+1 and *.98 to be sure we are withing the active volume
	    if (xpos > pot.GetXMAX()*pot.GetBinSizex()-2.) xpos = pot.GetXMAX()*pot.GetBinSizex()-2.;
	    if (xpos <1. ) xpos = 2.;
	    //	    cout << "xpos = " << pot.GetXMAX() << " " << xpos << endl;


	    carriers.emplace_back(Carriers());
	    carriers[carriers.size()-1].Setx(xpos);
	    carriers[carriers.size()-1].Sety(ypos);
	    carriers[carriers.size()-1].SetCharge(-1);
	    carriers[carriers.size()-1].Setinside(1);    // yes
	    carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!

	    //	    cout << "i =" << i << " x-edge " << xpos<< " y " << ypos <<endl;

	    carriers.emplace_back(Carriers());
	    carriers[carriers.size()-1].Sety(ypos);
	    carriers[carriers.size()-1].Setx(xpos);	//posiziona la lacuna
	    carriers[carriers.size()-1].SetCharge(1);
	    carriers[carriers.size()-1].Setinside(1);    // yes
	    carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole
	    //	    SumPairs++;
	  }
	SumSteps +=PairsPer5Micron[mm];
	double eradius= 2*PairsPer5Micron[mm]*0.003*Precision/(0.5*gui->GetNumberP());

	if (!gui->GetLess2DPlot() )
	  {
	    gui->Getcanvasp()->cd();
	    ellipse->DrawEllipse(xpos, ypos,eradius,eradius,0.,360.,0.);
	  }
      }
    if (!gui->GetLess2DPlot())   cout << "Updating Canvas, Drawing Ellipses " << endl;
    if (!gui->GetLess2DPlot())   gui->Getcanvasp()->Update();
    delete ellipse;
    pot.Setmipcharge(carriers.size()/2);
}
//////////////////////////////////////////////////////////
void CreateChargesMipSide(Potentials &pot, std::vector<Carriers>& carriers, int hit, void* wfgui)   // crea cariche con MIP  da destra (3D trench)
{
    WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
    //    bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0;
    cout << "MIP SIDE" << endl;
    carriers.clear(); // do not accumulate carriers from previous events (batch mode)
    TEllipse *ellipse = new TEllipse();
    ellipse->SetFillStyle(0);

    TFile Myf("Geant_Vin.root");
    TH1F * EDist = nullptr;
    float EPair = 3.6;


    if (Myf.IsOpen())
      {
	if( gui->CallGetDetType() == 0 ||  gui->CallGetDetType() == 2)
	  {
	    EDist =  (TH1F*)Myf.Get("Silicon_Vin");
	  }
      }
    else
      cout << " Problem in opening the file Silicon_Vin" << endl;

    if (EDist == nullptr)
      {
	cout << "ERROR: histogram Silicon_Vin not available (Geant_Vin.root missing or detector type not supported): no charges created" << endl;
	delete ellipse;
	return;
      }

    int arraySize = (int)(pot.GetXMAX()*pot.GetBinSizex()/5) + 10;
    std::vector<int> PairsPer5Micron(arraySize, 0);
    int TotPairs = 0;
    int ll = 0;
    //    int SumPairs=0;
    int SumSteps=0;
    int mm = 0;
    int HMax = 0;
    //int HMin = 50000;
    float xpos = 0;
    float ypos = 0;
    int DistHisto = 5; //The histogram has the energy deposition every 5 microns
    float Path = (pot.GetXMAX()*pot.GetBinSizex());
    if (!gui->GetLess2DPlot())
    {
        pot.DriftPal();
        gui->Getcanvasp()->cd();
        gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event
		gui->DrawStrips();
    }

      //    float ypos = hit; //initial y position is specified by user and doesn't change
    int Precision = gui->GetPrecision();

    for (int il =0; il<=Path; il+=DistHisto)
    {
      float ran = EDist->GetRandom();

      //float ran = 75*gRandom->Gaus(0, 1.);
      PairsPer5Micron[ll] = ran*1e6/EPair;
      cout << " Pairs = " << ran*1e6/EPair  << " " << ran << endl;
      //PairsPer5Micron[ll] = gui->GetChargeEntry()*5.*exp(-1.*il/Laser1024Range);
      TotPairs +=PairsPer5Micron[ll];
      ll++;
    }

    TotPairs  *=1./Precision;

    if( gui->GetBatchOn()==false)    gui->GetEnhist()->Reset();


    for (mm = 0; mm<ll; mm++)
      {
	if( gui->GetBatchOn()==false)
	  {
	    if (mm != ll-1) gui->GetEnhist()->Fill(PairsPer5Micron[mm]);
	    if ( PairsPer5Micron[mm] > HMax)
	      {
		HMax = PairsPer5Micron[mm];
		gui->GetEnhist()->GetXaxis()->SetRangeUser(0.,  HMax*1.5);
	      }
	  }

	PairsPer5Micron[mm] *=1./Precision;




	for (int i=SumSteps; i<SumSteps+PairsPer5Micron[mm]; i++)
	  //   for (int i=0; i<TotPairs; i++)
	  {
	    ypos= hit;
	    xpos = (mm)*DistHisto+((i-SumSteps)/double(PairsPer5Micron[mm]))*double(DistHisto);

	    //+1 and *.98 to be sure we are withing the active volume
	    if (xpos > pot.GetXMAX()*pot.GetBinSizex()-2.) xpos = pot.GetXMAX()*pot.GetBinSizex()-2.;
	    if (xpos <1. ) xpos = 2.;
	    //	    cout << "xpos = " << pot.GetXMAX() << " " << xpos << endl;

	    carriers.emplace_back(Carriers());
	    carriers[carriers.size()-1].Setx(xpos);
	    carriers[carriers.size()-1].Sety(ypos);
	    carriers[carriers.size()-1].SetCharge(-1);
	    carriers[carriers.size()-1].Setinside(1);    // yes
	    carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!

	    //	    cout << "i =" << i << " x-edge " << xpos<< " y " << ypos <<endl;

	    carriers.emplace_back(Carriers());
	    carriers[carriers.size()-1].Sety(ypos);
	    carriers[carriers.size()-1].Setx(xpos);	//posiziona la lacuna
	    carriers[carriers.size()-1].SetCharge(1);
	    carriers[carriers.size()-1].Setinside(1);    // yes
	    carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole
	    //	    SumPairs = carriers.size()/2.;
	  }
	SumSteps +=PairsPer5Micron[mm];
	double eradius= PairsPer5Micron[mm]*0.003*Precision/(0.5*gui->GetNumberP());

	if (!gui->GetLess2DPlot() )
	  {
	    gui->Getcanvasp()->cd();
	    ellipse->DrawEllipse(xpos, ypos,eradius,eradius,0.,360.,0.);
	  }
      }
    if (!gui->GetLess2DPlot())   cout << "Updating Canvas, Drawing Ellipses " << endl;
    if (!gui->GetLess2DPlot())   gui->Getcanvasp()->Update();
    delete ellipse;
    pot.Setmipcharge(TotPairs);
}
//////////////////////////////////////////////////////////
void CreateChargesXRay(Potentials &pot, std::vector<Carriers>& carriers, int hitx, int hity, void* wfgui)   // crea coppie eh da Xray
{     // create electrons and holes, evenly distributed
  // 3.6 eV per pair as reported in
  // F. Scholze,a) H. Rabus, and G. Ulm
  // JOURNAL OF APPLIED PHYSICS VOLUME 84, NUMBER 5 1 SEPTEMBER 1998

  WFGUI* gui= (WFGUI*) wfgui; // pointer to gui
  bool CoutFlag = (gui->GetBatchOn() == false) ? 1:0;

  carriers.clear(); // do not accumulate carriers from previous events (batch mode)

  TEllipse *ellipse = new TEllipse();
  ellipse->SetFillStyle(0);


  double angle=0;
  if ( gui->GetAngle()<85) angle =gui->GetAngle()*(TMath::Pi()/180);
  else if (gui->GetAngle()>=85)
  {
      cout<<"Maximum angle = 45 deg"<<endl;
      angle=45*(TMath::Pi()/180);
  }

  double xangle=0;
  if (!gui->GetLess2DPlot())
    {
      pot.DriftPal();
      gui->Getcanvasp()->cd();
      gui->Getdhist()->Draw("COLZ2");	// COLZ2 = fast image rendering: same picture, the per-bin COLZ repaint took ~1 s per event

      gui->DrawStrips();
    }
  xangle=hitx+gRandom->Gaus(0,3);

  int Precision = gui->GetPrecision();
  float TotPairs  = pot.Getmipcharge()/Precision;
  pot.Setmipcharge(TotPairs);
  float ypos;

  cout << "Total e/h pairs  from the X-ray = " << TotPairs << endl;
  for (int i=0; i<TotPairs; i++)
    {
      if (hity > 2)
	ypos = hity+1.- i/((double) pot.Getmipcharge())*2;
      else
	ypos = hity;
      //      cout << "ypos = " << ypos << endl;
      if (ypos>=pot.GetYMAX()*pot.GetBinSizey()-ELECTRODE_DEPTH || ypos < ELECTRODE_DEPTH ) continue; //remove particles at the very edges

      carriers.emplace_back(Carriers());

      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle+(pot.GetYMAX()*pot.GetBinSizey()-ypos)*sin(angle)+gRandom->Gaus(0,1));
      carriers[carriers.size()-1].SetCharge(-1);
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetGainPart(false);  //is not a gain electron!
      // super-holes
      carriers.emplace_back(Carriers());
      carriers[carriers.size()-1].Sety(ypos);
      carriers[carriers.size()-1].Setx(xangle+(pot.GetYMAX()*pot.GetBinSizey()-ypos)*sin(angle) +gRandom->Gaus(0,1));	//posiziona la lacuna
      carriers[carriers.size()-1].SetCharge(1);
      carriers[carriers.size()-1].Setinside(1);    // yes
      carriers[carriers.size()-1].SetGainPart(false); 	//is not a gain hole
    }

  if ( CoutFlag && carriers.size()>1)	cout << "X-Ray range from " << carriers[1].Gety() << " to "<<carriers[carriers.size()-1].Gety()<<endl;




  //  double eradius= 2*TotPairs/gui->GetXRayRange()*5*0.03;
    double eradius= TotPairs*0.05;
    ellipse->DrawEllipse(xangle, hity,eradius,eradius,0.,360.,0.);
    //  for (int il = 0; il< gui->GetXRayRange(); il++)
    // {
    // if ((int) il % 5 == 0 && 	 !gui->GetLess2DPlot() )
    //	{
    //	  gui->Getcanvasp()->cd();
    //	  ellipse->DrawEllipse(xangle+(il-2.5)*sin(angle)+gRandom->Gaus(0,3), hity,eradius,eradius,0.,360.,0.);
    //	}
    //}
    if (!gui->GetLess2DPlot())   cout << "Updating Canvas, Drawing Ellipses " << endl;
    if (!gui->GetLess2DPlot())   gui->Getcanvasp()->Update();
    delete ellipse;
}
////////////////////////

// Sostituisce Lan.Landau(mpvL, sigmaL)
double get_energy_deposition(double d_total, std::mt19937& gen, std::uniform_real_distribution<double>& dist_unif) {


    // 1. Parametri dinamici in base allo spessore totale del sensore (d_total)
    double alpha = 1.84;
    alpha += 0.09*(d_total)/ 300.0;

    double m = 135.0; // Media desiderata (eV)
    double s = 200.0; // Sigma desiderata (eV)

    // Calcolo dei parametri mu e sigma per la distribuzione log-normale
    double var = s * s;
    double e_soft_mu   = std::log(m * m / std::sqrt(var + m * m));
    double SIGMA_SOFT  = std::sqrt(std::log(var / (m * m) + 1.0));



    // 2. Parametri fissi del modello
    const double T_MIN = 30.0;          // eV
    const double T_MAX = 5000000.0;     // 5 MeV
    const double XI = 19.0;             // Costante calibrazione
    const double LAMBDA = XI / T_MIN;   // Media urti per micron (~0.633)
    //    const double W_PAIR = 3.6;          // eV per coppia e/h

    // 3. Componente SOFT (Log-normal)
    std::lognormal_distribution<double> dist_soft(e_soft_mu, SIGMA_SOFT);
    double energy_sum = dist_soft(gen);



    // 4. Componente HARD (Poisson + Power Law)
    std::poisson_distribution<int> dist_poisson(LAMBDA);
    int n_collisions = dist_poisson(gen);

    for (int i = 0; i < n_collisions; ++i) {
        double r = dist_unif(gen);
        double T;

        // Metodo dell'inversione per T^-alpha
        if (std::abs(alpha - 2.0) < 1e-6) {
            T = T_MIN / (1.0 - r * (1.0 - T_MIN / T_MAX));
        } else {
            double p = 1.0 - alpha;
            double Tmin_p = std::pow(T_MIN, p);
            double Tmax_p = std::pow(T_MAX, p);
            double term = Tmin_p - r * (Tmin_p - Tmax_p);
            T = std::pow(term, 1.0 / p);
        }
	//	cout << T << " " <<  energy_sum <<  endl;
        energy_sum += T;
    }

    //   cout << d_total << " " << e_soft_mu << " " << SIGMA_SOFT << " " << alpha <<  " " <<   energy_sum  <<  " " << n_collisions << endl;

    // Restituisce il numero di coppie e/h (LConst)
    return energy_sum;
}

//////////////////////////////////////////////////////////////////////////////////////


void SetLorentz(std::vector<Carriers>& carriers, double b, double Temp, int DType,  double Fluence) {
  // assume Magnetic field entering the sensor
  double mu_e = 1.15*Mu_e(Temp, DType, Fluence); // Hall Mobility = 1.15 * mobility for electronn
  double mu_h = 0.72*Mu_h(Temp, DType, Fluence); // Hall Mobility = 0.72 * mobility for Hall
	for(size_t i=0; i<carriers.size(); i++)
	  {
	    if (carriers[i].GetCharge()==-1)
	      {
		carriers[i].Setetheta(atan(-mu_e*b)); //1.15
		carriers[i].Seththeta(0.0);
		//		carriers[i].SetCharge(-1);
	      }
	    else
	      {
		carriers[i].Setetheta(0.0);
		carriers[i].Seththeta(atan(mu_h*b)); //0.72
		// carriers[j].SetCharge(1);
	      }
	  }
}
//////////////////////////////////////////////////////////////////////////////////////
void CalculateCurrents(Potentials &pot, Field **dfield, Field **wfield, std::vector<Carriers>& carriers, void* wfgui, int Counter) //pot = un puntatore a dwpot!
{
	WFGUI* gui= (WFGUI*) wfgui; // pointer to gui

	//	const char* fileName = (gui->GetFileName())->c_str();
	const char* fileName = (gui->CallSetFileName())->c_str();

	stringstream ss;
	stringstream ss1;
	stringstream ss2;
	stringstream s3;
	stringstream s4;
	TLatex l;
	TLatex l4;

	//	ss << fileName << "_TW";
	// string  fileNameT = ss.str();
	// const char* fileNameTW = fileNameT.c_str();
	//	cout << " Wfield x at y = 3000, x = 2000, " << wfield[3000][2000].GetFieldx() << endl;

	ss1.str("");
	ss1 << fileName << "_" <<  Counter <<".txt" ;
	string  fileNameT1 = ss1.str();
	fileName = fileNameT1.c_str();

	TBox *bb1 = new TBox(0.,1.,1.,2);
	TBox *bb2 = new TBox(0.,1.,1.,2);
	TBox *bb3 = new TBox(0.,1.,1.,2);

	//nicolo
	//	gui->SetPrecision(1);
	int Precision = gui->GetPrecision();

	FILE* pfile =  NULL;
	//	FILE* pfileTW =  NULL;
	if (gui->GetFileNameOn() )
	  {
	    /*	    if (gui->GetBatchOn()==false)
	      {
		pfile =  fopen(fileName, "w");
		//	pfileTW =  fopen(fileNameTW, "w");
	      }
	    else
	      {
		//		pfile=  fopen(fileName, "a+");
		// pfileTW=  fopen(fileNameTW, "a+");
		pfile=  fopen(fileName, "w");
		//		pfileTW=  fopen(fileNameTW, "w");
	      }
	    */
	    pfile=  fopen(fileName, "w");
	    if (pfile==NULL)
	      {
		cout<<"Unable to open "<<fileName<< " file"<<endl;
		return;
	      }
	  }


	double TIMEUNIT= gui->GetSampling();	//time step in s



	int TMAX= (int) TIMEMAX; //Nicolo /;

	bool bStop=false;		//bool to join currentsthread
	double edpar=0;			// absolute value of E field
	double mu=0;				// carrier mobility
	double ynew=0;				// new y position of carrier after calculation
	double xnew=0;				// new x position of carrier after calculation
	double ex=0,ey=0;			// x and y component of drift field
	double qe=0,qh=0,qeh=0,qeg=0,qhg=0,qehg=0,qetot=0,qhtot=0,qtot=0;		// collected charge of electrons, holes and total

	double *itot=new double[TMAX];// total induced current
	double *ih=new double[TMAX];	// induced current of non gain holes
	double *ie=new double[TMAX];	// induced current of non gain electrons
	double *ieg=new double[TMAX];	// induced current of gain electrons
	double *ihg=new double[TMAX];	// induced current of gain holes
	double *ietot=new double[TMAX];//induced current of electrons
	double *ihtot=new double[TMAX];//induced current of holes
	double *VoscGraph=new double[TMAX];// total induced current for oscilloscope graph
	double *BBGraph=new double[TMAX];// total induced current for BB graph
	double *qtot_sh=new double[TMAX];// total induced current for oscilloscope graph
	double *itotQ = new double[TMAX];
	double *ihQ=new double[TMAX];	// induced current of non gain holes
	double *ieQ=new double[TMAX];	// induced current of non gain electrons
	double *iegQ=new double[TMAX];	// induced current of gain electrons
	double *ihgQ=new double[TMAX];	// induced current of gain holes


  // This is for updating the calculating/status label every x
  // milliseconds instead of every x loop iterations: this can
  // make the process much faster when steps take little time
  std::chrono::steady_clock::time_point lastLabelUpdate = std::chrono::steady_clock::now();


	int Thickness = (int) pot.GetYMAX()*pot.GetBinSizey() + 1; // +1: ensures iy=(int)y never hits array bound near top electrode
	//	cout << "detector thickness = " << Thickness << endl;
	//	double SpreadSpeed = 1E-6; //  density/micron/picosecond (density = 100, spreadspeed = 0.1)
	//	double SpreadDy = 0;// SpreadSpeed*TIMEUNIT*1e12 ; //  micron/picosecondo

	//	cout << "Spread Dy in each timeunit = " << SpreadDy << " [um]" << endl;
	//	int PIndex;
	//	int MinDensity = 10; //minimim density to cause spread
	int *Density_e = new int[Thickness]{};
	int *Density_h = new int[Thickness]{};


	double  *electric_field_e = new double[Thickness]{};
	double  *electric_field_h = new double[Thickness]{};

	double r_ij;
	//	double Average;

	const double Qe = 1.6E-19; //
	const double epsilon = 11.7; //
	const double k_e = 8.99e9;  // Coulomb's constant (N·m²/C²)

	// double *ShaperGraph=new double[TMAX];//  Shaper graph
	double gain=0;

	int firstfreeslot= carriers.size();

	//	cout << "FirstfreeSlot = " << firstfreeslot << endl;

	//	int carrierslimit=0;



	//	std::time_t t_now = std::time(0);

	TRandom3 *xi = new TRandom3(0);	// seed 0 = unique random seed (the clock seed had 1 s resolution)

	//	double rand = xi->Uniform();
	//	double vabs=0,rx=0,ry=0,vdiffy=0,vdiffx=0; // absolute value of diffusion velocity
	//double me = 0.26*m0; // mass of electron see: DOI: 10.1109/TNS.2009.2021426
	//double mh = 0.36*m0; // mass of holes
	double Temp = gui->GetT();
	// double m=0;  //temporary mass value

	//Nicolo'
	int IMax = 0; //Max index of currents
	int IMaxSh = 0; //Max index of currents
	// int NIsysMax = 0;
	int NCSA_der0=0;
	int NBB_der0=0;
	double TimeMax = 0; //Max time of window
	double tau_CSA_RC=0;
	//	double tau_CSA_BW=0;
	double tau_BW=0;
	double tau_BB_BW=0;
	double tau_BB_RC=0;
	double tau_C50=0;
	double tau_scope=0;
	double tau_BBA=0;
	double tau_RSD=0;
        int const_tauRSD = 0.;

	// double alpha_BB_LCR = 0;
	// double omega_BB_LCR = 0;
	// double alpha_CSA_LCR = 0;
	// double omega_CSA_LCR = 0;
	// double alpha_Osc_LCR = 0;
	// double omega_Osc_LCR = 0;

	// double s_1_BB_LCR = 0;
	// double s_2_BB_LCR = 0;

	// double s_1_CSA_LCR = 0;
	// double s_2_CSA_LCR = 0;

	// double s_1_Osc_LCR = 0;
	// double s_2_Osc_LCR = 0;

	double tau=0;
	double Jitter = 0;


	for(int i=0; i<TMAX; i++) { // initialize currents to zero
	      itot[i]=0.0;
	      ie[i]=0.0;
	      ih[i]=0.0;
	      ieg[i]=0.0;
	      ihg[i]=0.0;
	      ihtot[i]=0.0;
	      ietot[i]=0.0;
	      VoscGraph[i]=0.0;
	      BBGraph[i]=0.0;
	      qtot_sh[i]=0.0;
	}



	// irradiation effects
	double DiffDistance=0;
	//	double b_e = gui->GetBetaElectrons();
	//	double b_h = gui->GetBetaHoles();

	// mobility && temperatures

	double beta_e = BETA_0_E*pow((Temp/300),BETA_EXP_E);
	double beta_h = BETA_0_H*pow((Temp/300),BETA_EXP_H);
	double inv_beta_e = 1./beta_e;
	double inv_beta_h = 1./beta_h;
	double mu_e = Mu_e(Temp, gui->CallGetDetType(), gui->GetFluence());
	double mu_h = Mu_h(Temp, gui->CallGetDetType(), gui->GetFluence());
	//	double mu_e_over_v_e = (double) MU_E_300/VESAT_300;//(mu_e/Vsat_e(Temp, gui->CallGetDetType()));
	// double mu_h_over_v_h = (double) MU_H_300/VHSAT_300;// (mu_h/Vsat_h(Temp, gui->CallGetDetType()));
	double mu_e_over_v_e = (mu_e/Vsat_e(Temp, gui->CallGetDetType()));
	double mu_h_over_v_h = (mu_h/Vsat_h(Temp, gui->CallGetDetType()));
	double BField = gui->GetBField();

	// Use E field in the middle of the sensor to calculate the hall mombility and the Lorents angle theta1, theta2
	ey=dfield[pot.GetYMAX()/2][pot.GetXMAX()/2].GetFieldy(); // y component of EField in the middle of the detector
	edpar=sqrt(ey*ey);	// calculate abs. value of field
	double mu_e_hall=1.1*mu_e/(pow(1+pow((mu_e_over_v_e*edpar),beta_e),inv_beta_e)); // electron mobility
	double mu_h_hall=0.72*mu_h/(pow((1+pow((mu_h_over_v_h*edpar),beta_h)),inv_beta_h));
	double theta1= atan(-mu_e_hall*BField);  // lorentz angle of electrons
	double theta2= atan(mu_h_hall*BField);// lorentz angle of holes


	Field** tempdf1;	 // temporary field for electrons
	tempdf1 = new Field*[(pot.GetYMAX())]; // allocate memory
	for (int i = 0; i < (pot.GetYMAX()); i++) tempdf1[i] = new Field[(pot.GetXMAX())];

	RotateField(pot,tempdf1,dfield,theta1); // rotate field vectors about theta1 for calculation of drift velocity

	Field** tempdf2; // temporary field for holes
	tempdf2 = new Field*[(pot.GetYMAX())]; // allocate memory vettore di puntatori a field
	for (int i = 0; i < (pot.GetYMAX()); i++) tempdf2[i] = new Field[(pot.GetXMAX())];
	RotateField(pot,tempdf2,dfield,theta2); // rotate field vectors about theta2 for calculation of drift velocity

	cout << "Lorentz angle for electrons: "<< theta1*360./6.28 << " and for Holes: " <<  theta2*360./6.28 << " degrees" << endl;

	int totaltime = TMAX;	//total simulation time, IT CAN BE CHANGED
	float ygainlow =  gui->Getygainlow();
	float ygainhigh =  gui->Getygainhigh();
	cout << "Gain starts at = " <<  gui->Getygainlow() <<  " and ends at = " << gui->Getygainhigh() << endl;
	//	double gainlayerthickness =  ygainhigh-ygainlow;


    /*
     //effects of irradiation on electron mobility

    if (fluence >0){

        double temperature = gui->GetT();

        //define constants whose values are experimentally determined for various fluences
        double a = 4.2*pow(10,6);
        double alfa = -1.4;
        double b = 0;
        double c = 0;
        double d = 0;

        //all data from WFM and just for electronrmend by any other work, but it's a recent work, not really confo

        if (fluence>=0.1 && fluence<1){
            b = 1.5;
            c = pow(10,7);
            d = 1.6*pow(10,3);
        }
        if (fluence>=1 && fluence<10){
            b = 1.8;
            c = 2*pow(10,6);
            d = pow(10,3);
        }
        if (fluence>=10 && fluence<100){
            b = 3;
            c = 6.5*pow(10,5);
            d = pow(10,3);
        }
        if (fluence>=100 && fluence<1000){
            b = 3;
            c = 5*pow(10,5);
            d = pow(10,3);
        }

        mu_e = pow(10,-4)/(1/(a*pow(temperature,alfa))+1/(b*pow(temperature,1.5))+1/(c*pow(temperature,-1))+1/(d*pow(temperature,0.5)));//converted it from cm^2 in the article to m^2 here

    }
    */


	if(gui->GetBatchOn()==false)
	{
	    cout << "Mobility e = " << mu_e << " [m2/(V*s)]" << " Mobility h = " << mu_h << " [m2/(V*s)]"<< endl;

	    cout << "V Saturation:  e = " << Vsat_e(Temp, gui->CallGetDetType()) << " [m/s]"<<  "  h = " << Vsat_h(Temp,gui->CallGetDetType() ) << " [m/s]"<<endl;
	    cout << "Maximum time limit simulated " << TMAX*TIMEUNIT*1e9 << " nanoseconds "<<endl;
	}

	//	double dist = 0;
	//double InitX = 0;
	//double InitY = 0;
	double itot_max= 0;
	double Iout_max_Scope= 0;
	double BBout_max= 0;
	double BBout_min= 0;
	double BBGraph_der_max= 0;
	double BBGraph_der_min= 0;
	double BBout04_max= 0;
	double BBout04_min= 0;
	double sh_max= 0;
	double sh_min= 0;
	double sh_der_max= 0;
	double sh_der_min= 0;
	int Nsh_der_max= 0;
	int NBB_der_max= 0;
	int NBB_der_min= 0;

	float Der_min = 0;
	float Der_max = 0;


	//	float DielConst;
	//	if( gui->CallGetDetType() == 0 ||  gui->CallGetDetType() == 2)
	//  {
	//   DielConst = 11.9;
	//  }
	//else
	//  {
	//   DielConst = 5.7;
	//  }

	//	double DCap = (gui->GetSWidth()*gui->GetSWidth())/(pot.GetYMAX()*pot.GetBinSizey())*DielConst*8.854e-3; //fF Backplane
	//	DCap += 0.017*DielConst*4*gui->GetSWidth(); //fF side
	//	DCap += 50; //fF fixed


	double TRiseSCA = gui->GetTRise()*1e-9;  // CSA
	double TFallSCA = gui->GetTFall()*1e-9;  //CSA

	double TauRise = TRiseSCA/2.2;
	double TauFall = TFallSCA/2.2;

	if(TauRise == TauFall) TauRise *= 0.9;

	//	double Noise =  2.*DCap/sqrt(TRiseSCA*1e9); // ~ 300 electron of Noise at 5.5 ns shaping time (NA62)

	//CSA parameters


	double CSATransImp = gui->GetShTrans(); //Transimpedance amplifier
	float CSA_Noise = gui->GetShNoise();

	//BB Amplifier parameters (50 input impedance fixed)


	double BBBW = gui->GetBBBW(); // BB BW
	float BB_Noise = gui->GetBBNoise(); //BB Noise
	int BBGain = gui->GetBBGain(); //BB gain
	double BBImp = gui->GetBBImp(); // BB input impedance
	bool FVTh = true;
	bool BBFVTh = true;

	//	cout << BBImp<< endl;

	//	double RSDC1 = 0.0002;
	//	double RSDC2 = 1.934;

	tau_C50 = 1.0e-12*50.*gui->GetCDet(); //Oscil. RC
	tau_BW = (gui->GetOscBW() > 0) ? 0.35/(1.0e9*gui->GetOscBW())/2.2 : 0.0; // System BW with Scope (0 = unlimited BW)

	tau_BB_RC = 1.0e-12*BBImp*gui->GetCDet(); // BB RC
	tau_BB_BW = (BBBW > 0) ? 0.35/(1.0e9*BBBW)/2.2 : 0.0; // System BW with BB (0 = unlimited BW)

	tau_scope = sqrt(pow(tau_C50,2)+pow(tau_BW,2));
	tau_BBA =  sqrt(pow(tau_BB_RC,2)+pow(tau_BB_BW,2));


	tau_CSA_RC =  1.0e-12*gui->GetCSAImp()*gui->GetCDet();



	// float Inductance = gui->GetLDet()*1.0e-9;

	//alpha_BB_LCR = BBImp/(2.*Inductance);
	//omega_BB_LCR  = 1./pow(Inductance*gui->GetCDet()*1.0e-12,0.5);
	/// s_1_BB_LCR =  - alpha_BB_LCR + pow( pow(alpha_BB_LCR,2.) - pow(omega_BB_LCR,2.),0.5);
	/// s_2_BB_LCR =  - alpha_BB_LCR - pow( pow(alpha_BB_LCR,2.) - pow(omega_BB_LCR,2.),0.5);

	//alpha_CSA_LCR = gui->GetCSAImp()/(2.*Inductance);
	//omega_CSA_LCR = 1./pow(Inductance*gui->GetCDet()*1.0e-12,0.5);
	/// s_1_CSA_LCR =  - alpha_CSA_LCR + pow( pow(alpha_CSA_LCR,2.) - pow(omega_CSA_LCR,2.),0.5);
	/// s_2_CSA_LCR =  - alpha_CSA_LCR - pow( pow(alpha_CSA_LCR,2.) - pow(omega_CSA_LCR,2.),0.5);

	//    alpha_Osc_LCR = 50./(2.*Inductance);
	// omega_Osc_LCR = 1./pow(Inductance*gui->GetCDet()*1.0e-12,0.5);
	/// s_1_Osc_LCR =  - alpha_Osc_LCR + pow( pow(alpha_Osc_LCR,2.) - pow(omega_Osc_LCR,2.),0.5);
	/// s_2_Osc_LCR =  - alpha_Osc_LCR - pow( pow(alpha_Osc_LCR,2.) - pow(omega_Osc_LCR,2.),0.5);


	// cout << "Taufall_CSA_RC" << taufall_CSA_RC << endl;

	//AR pag 382
	float TauRise_CSA = sqrt(pow(TauRise,2)+pow(tau_CSA_RC,2));  // convolution of the CSA rise time and the current RC
	float TauFall_CSA = sqrt(pow(TauFall,2)+pow(tau_CSA_RC,2));

	double CSA_BallDef = std::pow(TauRise_CSA/TauFall_CSA, TauRise_CSA/(TauFall_CSA-TauRise_CSA));
	double CSA_Tpeak = TauRise_CSA/(1.-TauRise_CSA/TauFall_CSA)*std::log(TauFall_CSA/TauRise_CSA);





	//	cout << "Ratio alpha/omega = " << alpha_LCR/omega_LCR << " " << alpha_LCR << " " << omega_LCR <<  endl;
	//	cout << "s1,s2 = "  << s_1_LCR << " " << s_2_LCR <<  endl;

	double STime = 0;
	int IintTime= 0;
	float GainScale =  0;  // for events with forced gain
	float ChargeScale =  0; // for events with no timewalk
	float HistoMax = 0;
	float ExChargeCloud = 0;
	float Hoffset = 0;
	float QAverage = 0 ;
	int xLat = 0;
	float Pair = 0;
	int LostCarriers = 0;
	int ActiveCarriers = 0;
	int ActiveCarriersm1 = 0;
	int IngainCarriers = 0;
	int i = 0;
	int UnderSampling = 2;
	double MinTStep = 2E-12;

	const double binSizeX = pot.GetBinSizex();
	const double binSizeY = pot.GetBinSizey();
	const double yMax = pot.GetYMAX() * binSizeY;
	// DiffDistance is computed per carrier inside the drift loop, using the local
	// mobility mu. (It used to be computed here, where mu is still 0: the diffusion
	// step was always zero and the diffusion checkbox had no effect.)
	double ScreenedGain = 0;
	if (gui->GetScreenedGain())
	  ScreenedGain = gui->GetScreenedGainEntry();




	//	tau = sqrt( pow( (double) ((0.35/(1.0e9*gui->GetOscBW()))/2.2),2.0) + pow( (double) ((1.0e-12*gui->GetCSAImp()*gui->GetCDet())),2.0));

	if (gui->GetOscOn()==true)
	  {

	    IintTime =  TMath::Max((int) 3*tau_BBA, (int) 2*(TRiseSCA+TFallSCA))/double(TIMEUNIT);  //Extra bins for integration time



	    if (gui->GetBatchOn()==false)
	      {


		//	    cout << "Predicted System Tau (C_det * R=50 Ohm)= " << tau_CSA_RC*1e9tau_CSA_RC*1e9 << " ns" << endl;
		cout << "Oscilloscope  BW = " << gui->GetOscBW() << " GHz" << endl;
		//		cout << "CSA Int. Time (10-90 %)= " <<  TRiseSCA*1e9 << " ns" << endl;
		//	cout << "CSA Fall Time = " << TFallSCA*1e9 << " ns" << endl;
		//	    cout << "Shaper Threshold set at VTh = " << VTh << " fC" << endl;
		//	    cout << "CSA Threshold set at VTh = " << CSAVth << " mV" << endl;

	      }
	  }


	double timeunit = TIMEUNIT;
	double beta_electrons = 0.0; //proportionality constant for electrons (in untis of 10^-13 cm^2/ns, later will be corrected from ns to the loop time via the use of timeunit)
	double beta_holes = 0.0; //proportionality constant for holes (in untis of 10^-13 cm^2/ns, later will be corrected from ns to the loop time via the use of timeunit)
	double trapping_probability_electrons = 0.0;
	double trapping_probability_holes = 0.0;
	double tau_e = 0.0; // in  units given by timeunit
	double tau_h = 0.0; // in units given by timeunit
	double tau_tote = 0.0; // in units given by timeunit
	double tau_toth = 0.0;


	double ScreeningE = 0;
	bool NoGain = 0;
	double fluence = gui->GetFluence()*1E-14;


	if (fluence != 0)
	  {


	    cout << "Latest tau  from I. Mandi et al 2020 JINST 15 P11018 " << endl;


	    tau_e = 540/pow(gui->GetFluence()/1E16,0.62)/1000;
	    tau_h = 0.86*tau_e;// *(beta_electrons/beta_holes);

	    cout << "Electron lifetime: "<< tau_e  << " [ns] " << "Holes lifetime: "<< tau_h <<  " [ns] "  << endl;
	    cout << "(it was tau_e = " <<    1./(beta_electrons*fluence) << " tau_h = " << 1./(beta_holes*fluence) << ")" << endl;


	    tau_tote = tau_e;// sqrt( pow(tau_e_const,2) + pow(tau_e,2)) ; //lifetime saturates to a minimum, does not decreases to zero
	    tau_toth = tau_h; // sqrt( pow(tau_h_const,2) + pow(tau_h,2));

	    //	trapping_probability_electrons =  1./phie_const ;
	    //trapping_probability_holes = 1./phih_const;

	    trapping_probability_electrons =  (timeunit/pow(10,-9))/tau_tote  ;
	    trapping_probability_holes = (timeunit/pow(10,-9))/tau_toth;





	    char estring[20];  // stack-allocated: no leak, correct sizeof
	    estring[0] = '\0';
	    if (trapping_probability_electrons > 0) snprintf(estring, 20, "%.2lf", (timeunit/pow(10,-9))/trapping_probability_electrons );

	    char hstring[20];
	    hstring[0] = '\0';
	    if (trapping_probability_holes > 0)  snprintf(hstring, 20, "%.2lf", (timeunit/pow(10,-9))/trapping_probability_holes);

	    //gui->SetQLabel(qestring,qhstring,qehstring,qegstring,qhgstring,qehgstring);	// Update Labels in gui
	    gui->SetLTLabel(estring,hstring);


	  }


	// Pre-compute gain ionization LUT: gainLUT_e/h[idx] = exp(alpha(E_idx) * binSizeY * 1e-6)
	// This precomputes the per-bin gain multiplier for all E values, eliminating exp() +
	// GetGainvalue() from the innermost carrier loop (hot path in LGAD simulations).
	// Must be declared before the goto CALIB below to avoid C++ jump-over-init error.
	const int    GAIN_LUT_SIZE     = 8192;
	const double GAIN_LUT_EMAX     = 1.5e8;  // V/m = 1500 kV/cm (well above breakdown)
	const double GAIN_LUT_INV_STEP = GAIN_LUT_SIZE / GAIN_LUT_EMAX;
	const int    gainKindForLUT    = gui->GetGainKind();
	std::vector<double> gainLUT_e(GAIN_LUT_SIZE + 1, 1.0);
	std::vector<double> gainLUT_h(GAIN_LUT_SIZE + 1, 1.0);
	if (gainKindForLUT != 0) {  // skip build when gain is off (GainKind==0)
	    for (int ti = 0; ti <= GAIN_LUT_SIZE; ti++) {
		double E = ti / GAIN_LUT_INV_STEP;
		gainLUT_e[ti] = exp(gui->GetGainvalue(E, -1, gainKindForLUT) * binSizeY * 1e-6);
		gainLUT_h[ti] = exp(gui->GetGainvalue(E, +1, gainKindForLUT) * binSizeY * 1e-6);
	    }
	}

	// Pre-compute mobility LUT: muLUT_e/h[idx] = mu(E_idx) via Canali/velocity-saturation model.
	// Eliminates two nested pow() calls per carrier per timestep -- the real hot path.
	// All parameters (mu_e, mu_e_over_v_e, beta_e, inv_beta_e, etc.) are constants for this run.
	// Must also be declared before goto CALIB to avoid C++ jump-over-init error.
	const int    MU_LUT_SIZE     = 8192;
	const double MU_LUT_EMAX     = 1.5e8;  // V/m -- same range as gain LUT
	const double MU_LUT_INV_STEP = MU_LUT_SIZE / MU_LUT_EMAX;
	std::vector<double> muLUT_e(MU_LUT_SIZE + 1);
	std::vector<double> muLUT_h(MU_LUT_SIZE + 1);
	for (int ti = 0; ti <= MU_LUT_SIZE; ti++) {
		double E = ti / MU_LUT_INV_STEP;
		muLUT_e[ti] = mu_e / pow(1.0 + pow(mu_e_over_v_e * E, beta_e), inv_beta_e);
		muLUT_h[ti] = mu_h / pow(1.0 + pow(mu_h_over_v_h * E, beta_h), inv_beta_h);
	}

	// Frees what has been allocated up to the transport loop: used when the
	// calculation ends early (Stop button, breakdown, too many carriers).
	auto freeTransport = [&]() {
	  delete[] itot; delete[] ih; delete[] ie; delete[] ieg; delete[] ihg;
	  delete[] ietot; delete[] ihtot; delete[] VoscGraph; delete[] BBGraph; delete[] qtot_sh;
	  delete[] itotQ; delete[] ihQ; delete[] ieQ; delete[] iegQ; delete[] ihgQ;
	  delete[] Density_e; delete[] Density_h;
	  delete[] electric_field_e; delete[] electric_field_h;
	  delete bb1; delete bb2; delete bb3;
	  for (int k = 0; k < pot.GetYMAX(); k++) { delete[] tempdf1[k]; delete[] tempdf2[k]; }
	  delete[] tempdf1; delete[] tempdf2;
	  delete xi;
	  if (pfile) fclose(pfile);
	};

	// Read once per event: these getters parse the GUI text boxes, and calling
	// them per carrier per time step took ~40% of the event time.
	const float yGainLayerLow  = gui->Getygainlayerlow();
	const float yGainLayerHigh = gui->Getygainlayerhigh();

	if (gui->GetCalibFlag()) goto CALIB;

	gui->Getchist()->SetMarkerColor(2);
	gui->Getchist()->SetMarkerStyle(2);
	gui->Getchist()->SetMarkerSize(0.1);

	gui->Getchhist()->SetMarkerColor(4);
	gui->Getchhist()->SetMarkerStyle(4);
	gui->Getchhist()->SetMarkerSize(0.1);


	gui->Getctothist()->SetMarkerColor(3);
	gui->Getctothist()->SetMarkerStyle(3);
	gui->Getctothist()->SetMarkerSize(0.1);

	//	cout << "Time for calculating the event: " << time->TDatime::GetTime() - time_old <<  " [s]" << endl;
	//	time_old = time->TDatime::GetTime();
	//	cout << " Before totaltime " << endl;
	for (int i=0; i<totaltime; i++)	 // timestep loop start
	  {
	    if (gui->Getstopped()==true)
	       {
		 bStop=true;
		 break;
	      }
	    //if(i==2) return;


	    /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
	    if (gui->GetShowCur())
	      {
		gui->Getchist()->Reset();
		gui->Getchhist()->Reset();
		gui->Getctothist()->Reset();

	      }

	    int xqmin = 1000;
	    int yqmin = 1000;
	    int xqmax = 0;
	    int yqmax = 0;
	    //	  cout << i << " -20 " << gui->Getchist()->GetMaximumStored() << endl;

	    //	    carrierslimit=firstfreeslot-1;

	    if(i==0 && gui->GetBatchOn()== true)
	      {
		// this is the # at the beginning of the event, at t = 0
		//		if (gui->GetParticleType() != 8)  gui->GetEnhist()->Fill(firstfreeslot/2*Precision/(pot.GetYMAX()*binSizeY));
		if (gui->GetParticleType() != 8)  gui->GetEnhist()->Fill(gui->GetNumPairs()/(yMax));
		else  gui->GetEnhist()->Fill(firstfreeslot/2*Precision/(pot.GetXMAX()*binSizeX));
		//		cout<< "t= "<<i<<" firstfreeslot= "<<firstfreeslot<< " ActiveCarriers =  " <<  ActiveCarriers << " " << endl;

	      }




	    // cout << "carrierslimit = " << carrierslimit << endl;
	    int PosBinx = 0;
	    int PosBiny = 0;
	    IngainCarriers = 0;

	    for (int j=0; j<Thickness; j++)
	      {
		Density_e[j] = 0;
		Density_h[j] = 0;
	      }


	    bool error_occurred = false;

	    // checked once per timestep (not per carrier); see the Fill block below
	    const bool FillChargeHists = gui->GetShowCur() || gui->GetChargeCloud();

	    // #pragma omp parallel for private(PosBinx, PosBiny, ex, ey, mu, edpar, xnew, ynew)  shared(error_occurred) reduction(+:ie[i], ih[i], ieg[i], ihg[i])



	    for (size_t j=0; j<carriers.size() ; j++) // loop on carriers
	      {
		if (i==1 && j ==0)
		  {
		    //		    int  thread_id = omp_get_thread_num();
		    //		    int total_threads = omp_get_num_threads();
		    // std::cout << "Total number of threads: " << total_threads << std::endl;
		  }

		// only if the charge is still inside the detector and if it is initialized

		//		if (carriers[j].Getinside()!=0 && carriers[j].Getinside()!=-1)	//if charges are inside the detector
		if (carriers[j].Getinside()==1)	//if charges are inside the detector
		  {

		    //	    cout << "carrierslimit " << carrierslimit <<  " j = " << j << " charge = " << carriers[i].GetCharge() << endl;
		    PosBinx = (int) (carriers[j].Getx()/binSizeX);
		    PosBiny = (int) (carriers[j].Gety()/binSizeY);
		    int iy    = (int) carriers[j].Gety();

		    // Bounds check: skip carriers that escaped the grid
		    if (PosBinx < 0 || PosBinx >= pot.GetXMAX() ||
			PosBiny < 0 || PosBiny >= pot.GetYMAX() ||
			iy < 0 || iy >= Thickness) {
		      carriers[j].Setinside(0);
		      LostCarriers++;
		      continue;
		    }

		    ExChargeCloud = 0;

		    // calculate drift velocity
		    if (carriers[j].GetCharge()==-1)	//electrons
		      {
			Density_e [iy] += Precision;
			ex=tempdf1[PosBiny][PosBinx].GetFieldx()+ExChargeCloud;
			ey=tempdf1[PosBiny][PosBinx].GetFieldy(); // y component of rotated E-field

			edpar=fabs(ey);		// mobility depends only on the y component of the field

			{int mu_e_idx = (int)(edpar * MU_LUT_INV_STEP);
			 if (mu_e_idx > MU_LUT_SIZE) mu_e_idx = MU_LUT_SIZE;
			 mu = muLUT_e[mu_e_idx];} // Vel satur. Canali model (LUT)
			//m=me;

			//Electrons drift toward higher Potential, so against E = -dV/dy

			carriers[j].SetVy(-mu*(ey+electric_field_e[iy]));
			carriers[j].SetVx(-mu*ex); // carrier velocity
			//carriers[j].Gety()  it's in micron

			// 	cout << "Position = " << carriers[j].Gety()  <<  " Vy = " << -mu*ey << " Ey = " << ey << endl;

			if(gui->Getdiffusionon()
			   &&  (carriers[j].Gety() <ygainlow-1. || carriers[j].Gety() > ygainhigh+1. )
			   && (carriers[j].Gety()< (yMax-ELECTRODE_DEPTH-1))
			   && (carriers[j].Gety()> ELECTRODE_DEPTH+1)
			   )

			  {
			    // Position diffusion
			    //	    double dist_from_center = (carriers[j].Gety() - (int) carriers[j].Gety()); // distance from the center of the cluster

			    DiffDistance = pow(2*mu*kB*Temp/ECHARGE*TIMEUNIT,0.5)*1e6; // length in micron, from the local mobility

			    // Diffusion along x
			    carriers[j].Setx(carriers[j].Getx()+DiffDistance*gRandom->Gaus(0,1)) ; // Set new position
			    // Diffusion along y

			    ynew = carriers[j].Gety()+1.*LONGDIF*DiffDistance*gRandom->Gaus(0,1);
			    if (ynew > ELECTRODE_DEPTH+1 && ynew< yMax-ELECTRODE_DEPTH-1 && ( ynew < ygainlow || ynew > ygainhigh)  )
			      carriers[j].Sety(ynew) ;
			  }
		      }
		    else					//holes
		      {
			Density_h [iy] += Precision;

			ex=tempdf2[PosBiny][PosBinx].GetFieldx()+ExChargeCloud;
			ey=tempdf2[PosBiny][PosBinx].GetFieldy(); // y component of rotated E-field
			//	edpar=sqrt(ex*ex+ey*ey);	// calculate abs. value of field
			edpar=fabs(ey);		// calculate abs. value of field

			{int mu_h_idx = (int)(edpar * MU_LUT_INV_STEP);
			 if (mu_h_idx > MU_LUT_SIZE) mu_h_idx = MU_LUT_SIZE;
			 mu = muLUT_h[mu_h_idx];} // hole (LUT)

			// m=mh;

			//Holes drift toward lower Potential, so with E = -dV/dy

			carriers[j].SetVy(mu*(ey + electric_field_h[iy])); // mu = m2/(V*s), ey = V/m
			carriers[j].SetVx(mu*ex); // carrier velocity

			//	cout <<  "Ps = " << (int) carriers[j].Gety()  << " " << ey << " " << electric_field_h[ (int) carriers[j].Gety()] << endl;
			// }


			// Diffusion only outside the gain layer
			if(gui->Getdiffusionon() && (carriers[j].Gety() <ygainlow-1 || carriers[j].Gety() > ygainhigh+1 ))
			  {

			    DiffDistance = pow(2*mu*kB*Temp/ECHARGE*TIMEUNIT,0.5)*1e6; // length in micron, from the local mobility
			    // Diffusion along x
			    carriers[j].Setx(carriers[j].Getx()+LONGDIF*DiffDistance*gRandom->Gaus(0,1)) ; // Set new position

			    // Diffusion along y
			    // away form the electrodes and not in the gain layer
			    // ynew = carriers[j].Gety()+ LONGDIF*DiffDistance;
			    //			    cout <<  " diffusion " << LONGDIF << " " << LONGDIF*DiffDistance << endl;

			    ynew = carriers[j].Gety()+1.*LONGDIF*DiffDistance*gRandom->Gaus(0,1);
			    // cout <<  " diffusion " << LONGDIF << " " << LONGDIF*DiffDistance <<  " xold = " << carriers[j].Getx() << " xnew = " << xnew << endl;

			    if (ynew > ELECTRODE_DEPTH+1 && ynew< yMax-ELECTRODE_DEPTH-1 && ( ynew < ygainlow || ynew > ygainhigh)  )
			      {
				carriers[j].Sety(ynew) ;
			      }
			  }

		      }



		    if (carriers[j].GetGainPart()==false)
		      {

			if (carriers[j].GetCharge()==-1)

			  ie[i]+=(-1)*(-1)*ECHARGE*(wfield[PosBiny][PosBinx].GetFieldx()*carriers[j].GetVx()
								+ wfield[PosBiny][PosBinx].GetFieldy()*carriers[j].GetVy());
			else

			  ih[i]+=(-1)*ECHARGE*(wfield[PosBiny][PosBinx].GetFieldx()*carriers[j].GetVx()
							   + wfield[PosBiny][PosBinx].GetFieldy()*carriers[j].GetVy());


		    }
		    else
		    {
			if (carriers[j].GetCharge()==-1)

			  ieg[i]+=(-1)*(-1)*ECHARGE*(wfield[PosBiny][PosBinx].GetFieldx()*carriers[j].GetVx()
								 + wfield[PosBiny][PosBinx].GetFieldy()*carriers[j].GetVy());
			else

			  ihg[i]+=(-1)*ECHARGE*(wfield[PosBiny][PosBinx].GetFieldx()*carriers[j].GetVx()
							    + wfield[PosBiny][PosBinx].GetFieldy()*carriers[j].GetVy());
		    }


		    // Calculate new position

		    ynew=carriers[j].Gety()+carriers[j].GetVy()*TIMEUNIT*1e6;
		    xnew=carriers[j].Getx()+carriers[j].GetVx()*TIMEUNIT*1e6; // in micron

		    if(xnew<=0) xnew=(pot.GetXMAX()*binSizeX)+xnew;     // periodic boundary conditions
		    if(xnew>=(pot.GetXMAX()*binSizeX)) xnew=0.0+(xnew-(pot.GetXMAX()*binSizeX));


		    bool ynewInside = false;

		    if (ynew  > ELECTRODE_DEPTH && ynew < yMax-ELECTRODE_DEPTH)  ynewInside = true;


		    if (!ynewInside || sqrt(ey*ey + ex*ex)< 100) // or Vfield too low
		      {

			carriers[j].Setinside(0);   // lost from below if AC, all if ! AC, remove it from further calculations
			// carriers.erase(carriers.begin() + j);
			LostCarriers++;
			continue; // Skip to next iterat
			//			goto NEXTCARRIER;

		      }

		    // fill the charge-position histograms only when something displays
		    // them: three TH2F::Fill per carrier per timestep are pure waste
		    // with "Show Currents" and the charge cloud both off
		    if (FillChargeHists)
		      {
			if (carriers[j].GetCharge() > 0 )
			  {
			    gui->Getchhist()->Fill(xnew, ynew ,  1.*Precision);
			    gui->Getctothist()->Fill(xnew, ynew , 1.*Precision);
			  }
			else
			  {
			    gui->Getchist()->Fill(xnew,  ynew , 1.*Precision);
			    gui->Getctothist()->Fill( xnew, ynew , -1.*Precision);
			  }

			 // #pragma omp critical
			{
			  if (xnew<xqmin) xqmin = xnew;
			  if (xnew>xqmax) xqmax = xnew;

			  if (ynew<yqmin) yqmin = ynew;
			  if (ynew>yqmax) yqmax = ynew;
			}
		      }


		    int PosBinyNew = (int) (ynew/binSizeY);



		    //		    double yold =  carriers[j].Gety();
		    double xold =  carriers[j].Getx();
		    int ngain = 0;
		    //bool yoldInside = false;

		    // GAIN Cycle

		    //Enters this cycle only if gain !=0

		    // if (gui->GetGainon() &&   (ynewInside || yoldInside)   )
		    if (gui->GetGainon())
		      {
			double LocalE = 0;
			//			ScreeningE = 0;
			gain = 1.;
			//	cout << " pippo" << endl;


			// Integral of the gain (LUT: precomputed exp(alpha(E)*binSizeY*1e-6) per bin)
			const double* gainLUT = (carriers[j].GetCharge() == -1) ? gainLUT_e.data() : gainLUT_h.data();

			if (PosBinyNew > PosBiny)
			    for (int kk = PosBiny; kk < PosBinyNew; kk++)
			      {
				int kkm1 = (kk > 0) ? kk-1 : 0;
				LocalE = (dfield[kk][PosBinx].GetFieldy()+dfield[kkm1][PosBinx].GetFieldy())/2.+ScreeningE;
				int lut_idx = (int)(fabs(LocalE) * GAIN_LUT_INV_STEP);
				if (lut_idx > GAIN_LUT_SIZE) lut_idx = GAIN_LUT_SIZE;
				gain *= gainLUT[lut_idx];
			      }
			else
			    for (int kk = PosBinyNew; kk < PosBiny; kk++)
			      {
				int kkm1 = (kk > 0) ? kk-1 : 0;
				LocalE = (dfield[kk][PosBinx].GetFieldy()+dfield[kkm1][PosBinx].GetFieldy())/2.+ScreeningE;
				int lut_idx = (int)(fabs(LocalE) * GAIN_LUT_INV_STEP);
				if (lut_idx > GAIN_LUT_SIZE) lut_idx = GAIN_LUT_SIZE;
				gain *= gainLUT[lut_idx];
			      }

			//			cout << " LocalE " << LocalE << " 	ScreeningE " << 	ScreeningE << endl;
			if (NoGain) gain = 1; // the gain is active only if there are initial carriers
			if (gain>1.)	// no threshold: a cut at 1.001 dropped the weak multiplication (mesh-dependent, ~3% of the gain)
			  {

			    gain = gain-1;
			    //			if (j==100) cout << " out " << endl;
			    if (gain>20)
			      {
				cout << "Local E = " << LocalE*1e-5 << " [kV/cm] " << "  Gain = " << gain<< endl;
				cout << "The diode is in breakdown!" <<endl;
				cout << "Reduce the gain to continue" <<endl;
				ss.str("");
				ss << "The diode is in breakdown! the program stops " ;
				gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);
				//	gui->GetCalculatingLabel()->SetTitle("Done.");
				gui->GetCalculatingLabel()->SetTitle(ss.str().c_str()); // update progess label title
				ActiveCarriers = 0;
				firstfreeslot = 0;
				error_occurred = true;
				continue; // Exit early if in breakdown
			      }


			    ngain  = xi->Poisson(gain);
			    //   if (gain>0)   cout << "Ngain == " << ngain << " Random Poisson number with mean " << gain << ": " <<  xi->Poisson(gain) << std::endl;


			    if (fabs (carriers.size() - gui->GetDimMaxCarriers())<50)
			      {
				cout << " Warning: " << endl;
				cout << " Carriers array at the limit, the program stops" << endl;
				cout << " Reduce your Gain Scale " << endl;
				cout << " You created more than "  << carriers.size()/2 << " particles" << endl;
				ss.str("");
				ss << "More than "  << carriers.size()/2 << " particles, the program stops" ;
				gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);
				//	gui->GetCalculatingLabel()->SetTitle("Done.");
				gui->GetCalculatingLabel()->SetTitle(ss.str().c_str()); // update progess label title
				ActiveCarriers = 0;
				firstfreeslot = 0;
				error_occurred = true;
				continue;


			      }

			    // This expression is the particle density, it can be used to decrease the gain at high density

			    //  cout << "xnew, ynew = " <<  xnew << ", " << ynew <<" bin  content = "<<
			    // gui->Getchist()->GetBinContent (gui->Getchist()->GetXaxis()->FindBin(xnew), gui->Getchist()->GetYaxis()->FindBin(ynew) ) << "\n";
			    for (int k=0;k<ngain; k++)
			      {


#pragma omp critical
				{
				  double xGain = xold+gRandom->Gaus(0,0.5);
				  double xMax_um = pot.GetXMAX()*binSizeX;
				  if (xGain < 0) xGain += xMax_um;         // periodic wrap
				  if (xGain >= xMax_um) xGain -= xMax_um;
				  carriers.emplace_back(Carriers());
				  carriers[carriers.size()-1].SetCharge(-1);	//creates gain electrons
				  carriers[carriers.size()-1].SetGainPart(true);
				  carriers[carriers.size()-1].Setinside(1);
				  carriers[carriers.size()-1].Sety(ynew);
				  carriers[carriers.size()-1].Setx(xGain);
				  carriers.emplace_back(Carriers());
				  firstfreeslot++;
				  carriers[carriers.size()-1].SetCharge(1);	//creates gain holes
				  carriers[carriers.size()-1].SetGainPart(true);
				  carriers[carriers.size()-1].Setinside(1);
				  carriers[carriers.size()-1].Sety(ynew);
				  carriers[carriers.size()-1].Setx(xGain);
				  firstfreeslot++;
				}

			      }//endfor


			  }
		      } //end if gain is set active in gui


		    if ( ynew > yGainLayerLow  && ynew < yGainLayerHigh   )
		      {
			carriers[j].SetIngainlayer(1);
			IngainCarriers++;
			//	cout << "pippo" << endl;
		      }
		    else
		      carriers[j].SetIngainlayer(0);

		    if (gui->GetCCEOn()){

		      double random_number = xi->Rndm();	// rand() was never seeded: same trapping sequence at every run

		      //trapping: reasoning is that carrier number scales as exp(-tr_pr*t), so each ns the N is reduced by a fraction which is exp(-tr_pr),
		      // thus the probability of not being trapped can be considered as the remainig fraction of carriers N/No= exp(tr_pr), and so the probability of being trapped is 1-exp(-tr_pr*t)
		      if (carriers[j].GetCharge()==-1 )
			{
			  if (random_number <= (1-exp(-trapping_probability_electrons))){//for electrons

			    carriers[j].Setinside(0);//the charge is trapped if the randomly generated number is lower than the trapping probability
			    // carriers.erase(carriers.begin() + j);
			    LostCarriers++;
			    continue; // Skip to next iteration
			    //    goto NEXTCARRIER;
			  }
			  else
			    {
			      carriers[j].Setx(xnew);	  // otherwise update position
			      carriers[j].Sety(ynew);
			    }
			}
		      else if (carriers[j].GetCharge()==1)
			{
			  if ( random_number <= (1-exp(-trapping_probability_holes))){//for holes
			    carriers[j].Setinside(0);//the charge is trapped if the randomly generated number is lower than the trapping probability
			    //carriers.erase(carriers.begin() + j);
			    LostCarriers++;
			    continue; // Skip to next iteration
			    //			    goto NEXTCARRIER;
			  }
			  else
			    {
			      carriers[j].Setx(xnew);	  // otherwise update position
			      carriers[j].Sety(ynew);
			    }
			}


		      continue;
		    }


		    // }
		    if ((ynew>=ELECTRODE_DEPTH) && (ynew<=yMax-ELECTRODE_DEPTH) && gui->GetCCEOn() == 0)
		      {
			carriers[j].Setx(xnew);	  // otherwise update position
			carriers[j].Sety(ynew);
		      }


		  }//end if charges inside detector

		  //	      NEXTCARRIER:
		  // continue;

	      }//end for carriers.size() loop
	    if (error_occurred) { freeTransport(); return; }

	    // check the flag once: this O(Thickness^2)-per-timestep loop used to spin
	    // through billions of empty iterations even with the charge cloud disabled
	    // (electric_field_e/h stay zero from their initialization in that case)
	    if (gui->GetChargeCloud()) // effect of the charges above and below on the field.
	      {
		for (int j=1; j<Thickness-1; j++)
		  {

		    electric_field_e[j] = 0;
		    electric_field_h[j] = 0;

		    for (int t = 1; t < Thickness-1; t++)
		      {
			//	   cout << " Density = " << i << " " << Densit y_h[i] <<  "  " << De nsity_e[i]  << endl;

			if (t!=j)
			  {
			    r_ij = (j-t)*1E-6; // distance in meter
			   //
			    double e_field_contribution = gui->GetDispersionEntry()* k_e * ( - Density_e[t]) * Qe / (epsilon * r_ij * r_ij);
			    electric_field_e[j] += (r_ij > 0 ? e_field_contribution : -e_field_contribution);  // Sign based on direction
			    e_field_contribution =  gui->GetDispersionEntry()* k_e * Density_h[t] * Qe / (epsilon * r_ij * r_ij);
			    electric_field_h[j] += (r_ij > 0 ? e_field_contribution : -e_field_contribution);  // Sign based on direction
			  }
		      }

		  }
	      } // end of thickness loop


	    float LocalEx = 0;
	    int Eradius = 50;

	    //	    // From a disk of uniform charge in 3D to its projection on the x-y plane (approximate)

	    if ( false && ( gui->GetChargeCloud() || gui->GetShowCur() ) )  // disabled: was if(1==2&&...)

	      {
		gui->GetExhist()->Reset();
		//		cout << " Time t = " << i << " " << yqmin << " < yq < " << yqmax << " " << xqmin << " < xq < " << xqmax << endl;

		int Calib = 50; // 100.; // parmeters to match TCAD


		for (int yq = yqmin; yq<yqmax+1;yq++)
		  {
		    int LocalQy = 0;
		    for (int xq = xqmin; xq<xqmax+1;xq++)
		      {
			LocalQy = gui->Getctothist()->GetBinContent(xq,yq);
			if (LocalQy!=0)
			  {
			    //  cout << " Time t = " << i << " at yq = " << yq << " Q = "  << LocalQy << endl;
			//LocalR = fabs(lxqmin-lxqmax)/4.;

			    //			Meanx = LocalxQy/LocalQy;

			    //			float InsideQ = 0;
			    for (int ilx = -Eradius;ilx<Eradius+1;ilx++)
			      if ( (xq+ilx) > 0 && (xq+ilx) <(pot.GetXMAX()*binSizeX) && ilx != 0)
				{
				  // This is a E field in [V/m] generated by LocalQ in [Q/micron]
				  // E = 1/(2pi epsilon * epsilon_si) * 1/r * Lambda
				  // Field ~ 1/r (EField of a charge in a 2D plane, x-z)
				  // LocalQy = unit of Charge in a micron
				  // ilx = distance in unit of Micron
				  // Local Ex = Field in V/m

				  LocalEx = Calib*240.*(ilx)/fabs(ilx)*LocalQy/fabs(ilx);
				  gui->GetExhist()->Fill((int) (xq+ilx), (int) (yq) , LocalEx );

				}

			  }


		      }
		  }


	      } // endo of ChargeCloud

	    //Nicolo cut



	    VoscGraph[i]=0;
	    BBGraph[i]=0;
	    NoGain = 0;
	    if (ie[i]+ih[i] == 0  ) NoGain = 1; // the gain is active only if there are initial carriers
	    IMax = i;
	    //   ActiveCarriers = (carrierslimit -  LostCarriers)*Precision;
	    IngainCarriers *=Precision; // restore the correct numbers of carriers
	    if (gui->GetScreenedGain())
	      {
		// Efield due to a 1 q on a 1 um2 // plate capacitor

		//		 gui->GetAngle());
		// cos(TMath::Pi()/180*gui->GetAngle());
		ScreeningE = IngainCarriers/pow(1E-6,2)*ECHARGE/(EPSILONR*EPSILON)*ScreenedGain;
		if ( gui->GetAngle() !=0) ScreeningE *=1./(1.+ fabs( gui->Getygainlow() - gui->Getygainhigh())*tan(TMath::Pi()/180*gui->GetAngle()));
		if (gui->CallGetDopingBulk() == NTYPE) ScreeningE *= -1; //reverse field for n bulk

		if (gui->GetParticleType()== 6)
		  {
		    //  cout << ScreeningE  << endl;
		    ScreeningE *=1./LASERSCR;
		     //cout << ScreeningE  << endl;
		    //cout << 1./LASERSCR << " " << gui->GetScreenedGainEntry() << " " << gui->GetScreenedGainEntry()*1./LASERSCR << endl;
		  }
	      }
	    //    if (gui->GetScreenedGain()) cout << "Screening E field = " <<  gui->GetScreenedGainEntry() << " [V/m]" << endl;


	    //	    cout <<"Active particles = " <<  ActiveCarriers <<  " m1 " << ActiveCarriersm1 <<  endl;
	    // cout << " " << fabs(itot[i]) << " " <<  fabs(ie[i]) << " " <<   fabs(ih[i]) << " " <<  fabs(ieg[i]) << " " <<  fabs(ihg[i]) << endl;
	    //	    if (fabs(itot[i-1]) < 1.e-9 && fabs(itot[i-10]) < 1.e-9 && i > 10 )
	    if(IMax*TIMEUNIT> 0.10*1E-9) // be sure there is enough time to develop a current
	      if ((fabs(itot[i]) < 5.e-9 && fabs(ie[i]) < 5.e-9 && fabs(ih[i]) < 5.e-9 && fabs(ieg[i]) < 5.e-9 && fabs(ihg[i]) < 5.e-9 && i > 10 &&
		   ( ActiveCarriers<300 || (fabs(ActiveCarriers - ActiveCarriersm1)/ActiveCarriers<0.01 && ActiveCarriers<600) )) )
		{
		  if (gui->GetBatchOn()==false)
		    cout << " ========= Results =================" << endl;
		  cout << "Current at 0 in  = " << IMax*TIMEUNIT*1e9 << " nanoseconds. Still active carriers = " << ActiveCarriers << endl;

		  break; // terminate loop as the current goes to 0
		}
	    ActiveCarriersm1 =  ActiveCarriers;

	    //	    if (fabs(itot[i]) > itot_max) itot_max = fabs(itot[i]);

	    if (gui->GetBatchOn()==false)
	      {
        if (std::chrono::steady_clock::now() > lastLabelUpdate + std::chrono::milliseconds(500)) {
          lastLabelUpdate = std::chrono::steady_clock::now();
          ss.str("");
          ss << "Time   " << i*TIMEUNIT * 1e9 << " [ns] " << " Active carriers = " << ActiveCarriers << " in gain layer: " << IngainCarriers;
          // ss << "Time   "<< i*TIMEUNIT*1e9 << " [ns] " << " Active carriers = " << ActiveCarriers << " Screening field: " << ScreeningE;
          gui->GetCalculatingLabel()->SetTitle(ss.str().c_str()); // update progess label title
          // cout <<  " Calculating current: Time   "<< i*TIMEUNIT*1e9 << " [ns] "  << endl;
        }
	      }

	    bool ShowField = false; // set to true to see the field from charge cloud
	    int  IntStep = yMax/30 +1;

	    //	    cout << " IntStep = " << IntStep << " i = " << i <<  endl;

	    if (gui->GetShowCur())
	      {


		if( (int)i%IntStep==0)
		  {

		    if (i==0)
		      {
			gui->Getcanvaspc()->Clear();
			if (ShowField) gui->Getcanvaspc()->Divide(3,1,0.004,0.004);
			else gui->Getcanvaspc()->Divide(2,1,0.004,0.004);
			gui->Getcanvaspc()->cd(1);
			gPad->SetLogy(0);
			gPad->SetLogz(1);
			gui->Getcanvaspc()->cd(2);
			gPad->SetLogy(0);
			gPad->SetLogz(1);
			gPad->SetRightMargin(0.1);

			if (ShowField)
			  {
			    gui->Getcanvaspc()->cd(3);
			    gPad->SetLogy(0);
			    gPad->SetLogz(1);
			    gPad->SetRightMargin(0.2);
			    gui->GetExhist()->SetStats(0);
			    gui->GetExhist()->SetTitle("Charge Cloud E Field  V/m");

			  }
			HistoMax = 35*gui->GetYGain();
			//gui->Getchist()->GetBinContent(gui->Getchist()->GetMaximumBin())*gui->GetYGain()/2;

			gui->Getchist()->SetMaximum(HistoMax);
			gui->Getchist()->SetStats(0);
			gui->Getchist()->SetTitle(" e^{-} Charge Distribution");
			gui->Getchist()->GetXaxis()->SetTitleSize(0.05);		// set title of x-axis
		       	gui->Getchist()->GetYaxis()->SetTitleSize(0.05);		// set title of x-axis
			gui->Getchist()->GetXaxis()->SetLabelSize(0.045);		// set title of x-axis
			gui->Getchist()->GetYaxis()->SetLabelSize(0.045);		// set title of x-axis

			gui->Getchhist()->SetMaximum(HistoMax);
			gui->Getchhist()->SetStats(0);
			gui->Getchhist()->SetTitle("h^{+} Charge Distribution");
			gui->Getchhist()->GetXaxis()->SetTitleSize(0.05);		// set title of x-axis
			gui->Getchhist()->GetYaxis()->SetTitleSize(0.05);		// set title of x-axis
			gui->Getchhist()->GetXaxis()->SetLabelSize(0.045);		// set title of x-axis
			gui->Getchhist()->GetYaxis()->SetLabelSize(0.045);		// set title of x-axis

			Hoffset = (  pot.Getpitch()/10*binSizeX > 30)? pot.Getpitch()/10*binSizeX : 30;

			//			cout << " xqmin, xqmax Hoffset " << xqmin << " " << xqmax << " " << Hoffset << endl;



			gui->Getchist()->GetXaxis()->SetRangeUser(xqmin-Hoffset,  xqmax+Hoffset);
			gui->Getchhist()->GetXaxis()->SetRangeUser(xqmin-Hoffset,  xqmax+Hoffset);

			gui->Getchist()->GetYaxis()->SetRange((int) 0,  pot.GetYMAX());
			gui->Getchhist()->GetYaxis()->SetRange((int) 0, pot.GetYMAX());
			gui->GetExhist()->GetYaxis()->SetRange((int) 0,  pot.GetYMAX());


			int bx3 =  (1 + pot.GetXMAX()/2 -  pot.Getwidth()/2)*binSizeX;
			int bx4 = (1 + pot.GetXMAX()/2 +  pot.Getwidth()/2)*binSizeX;

			int bx1 = bx3 - pot.Getpitch()*binSizeX;
			int bx2 = bx4 - pot.Getpitch()*binSizeX;

			int bx5 = bx3 + pot.Getpitch()*binSizeX;
			int bx6 = bx4 + pot.Getpitch()*binSizeX;

			if (bx1<xqmin-Hoffset) bx1 = xqmin-Hoffset;
			else if (bx1>xqmax+Hoffset) bx1 = xqmax+Hoffset;
			if (bx2<xqmin-Hoffset) bx2 = xqmin-Hoffset;
			else if (bx2>xqmax+Hoffset) bx2 = xqmax+Hoffset;

			if (bx3<xqmin-Hoffset) bx3 = xqmin-Hoffset;
			else if (bx3>xqmax+Hoffset) bx3 = xqmax+Hoffset;

			if (bx4<xqmin-Hoffset) bx4 = xqmin-Hoffset;
			else if (bx4>xqmax+Hoffset) bx4 = xqmax+Hoffset;

			if (bx5<xqmin-Hoffset) bx5 = xqmin-Hoffset;
			else if (bx5>xqmax+Hoffset) bx5 = xqmax+Hoffset;
			if (bx6<xqmin-Hoffset) bx6 = xqmin-Hoffset;
			else if (bx6>xqmax+Hoffset) bx6 = xqmax+Hoffset;

			int thickness = max(1.,gui->GetYMax()/50.);

			delete bb1;	// free the placeholder boxes created at function start (not drawn yet)
			delete bb2;
			delete bb3;
			bb1 = new TBox( bx1 , yMax-1.,bx2, yMax-1.+thickness);
			bb2 = new TBox( bx3 , yMax-1., bx4, yMax-1.+thickness);
			bb3 = new TBox( bx5 , yMax-1., bx6, yMax-1.+thickness);

			bb1->SetFillColor(1);
			bb2->SetFillColor(1);
			bb3->SetFillColor(1);

			xLat = xqmin-Hoffset+5;
			//bb = new TBox();

		      }

		    gui->Getcanvaspc()->cd(1);
		    gui->Getchist()->Draw("COLZ BB FB");
		    //		    gui->Getdhist()->Draw("SAME COT2N");

		    bb2->Draw();

		    if (gui->GetNStrips()>=2)
		      {
			bb1->Draw();
			bb3->Draw();
		      }

		    //		    std::stringstream ss;
		    ss.str("");
		    ss << " Time = "<< i*TIMEUNIT*1E9 << " [ns]" ;
		    //cout <<  ss.str() << endl;
		    //		    string text = "Time = "+ std::to_string (i*TIMEUNIT*1E9) + " [ns]" ;
		    //    TLatex l;
		    l.DrawLatex( (xLat>0)? xLat :  xqmin-Hoffset ,10,ss.str().c_str());

		    gui->Getcanvaspc()->cd(2);
		    gui->Getchhist()->Draw("COLZ");

		    bb2->Draw();

		    if (gui->GetNStrips()>=2)
		      {
			bb1->Draw();
			bb3->Draw();
		      }


		    if (ShowField)
		      {
			gui->Getcanvaspc()->cd(3);
			gui->GetExhist()->Draw("COLZ");
		      }
		    gui->Getcanvaspc()->Update();

		    //		    gui->Getcanvasp()->cd();
		    // l.DrawLatex( (xLat>0)? xLat : 0,10,ss.str().c_str());
		    //  gui->Getcanvasp()->Update();

		  } // Draw every 10 steps
	      } //end of show current

	    if (IMax*TIMEUNIT*1e9>59.9)
	      {
		cout <<  " ie = " << fabs(ie[i]) << "  ih = " << fabs(ih[i]) << " ieg = " << fabs(ieg[i]) << " ihg = " << fabs(ihg[i])
		     << " Active Carriers = "<< ActiveCarriers << " fraction =  "  << fabs(ActiveCarriers - ActiveCarriersm1)/ActiveCarriers << endl;
	      }

	    for (int j=(int)carriers.size()-1; j>=0; j--) // reverse loop: forward erase shifts indices, skipping carriers
	      {
		if (carriers[j].Getinside()!=1)
		  carriers.erase(carriers.begin() + j);
	      }
	    ActiveCarriers = carriers.size();
	  }//end for loop t

	if (bStop)	// Stop button: leave cleanly, without drawing partial results
	  {
	    cout << "Current calculation stopped by the user" << endl;
	    freeTransport();
	    return;
	  }

	for (int i=0;i<IMax+1;i++)
	  {
	    ie[i] *= Precision;
	    ih[i] *= Precision;
	    ieg[i] *= Precision;
	    ihg[i] *= Precision;

	    if (gui->Getabscuron())
	      {
		ie[i] = fabs(ie[i]);
		ih[i] = fabs(ih[i]);
		ieg[i] = fabs(ieg[i]);
		ihg[i] = fabs(ihg[i]);
	      }

	    itot[i]=ie[i]+ih[i]+ieg[i]+ihg[i];		// calculate total sum
	    qtot+=itot[i]*TIMEUNIT;		// sum up total collected charge
	    //cout << ie[i] << " " << ih[i] << " " << ieg[i] << " " << ihg[i] << " " << qtot << endl;
	    qe+=ie[i]*TIMEUNIT;			// sum up collected charge due to electrons motion
	    qh+=ih[i]*TIMEUNIT;			// sum up collected charge due to gain holes motion
	    qhg+=ihg[i]*TIMEUNIT;			// sum up collected charge due to gain holes motion
	    qeg+=ieg[i]*TIMEUNIT;			// sum up collected charge due to gain holes motion

	  }
	//	cout << " Endo of loop t " << endl;
	//here endo of current
	//	std::stringstream ss;
	cout  << "Done: Current = 0 at Time = "<< IMax*TIMEUNIT*1e9 << " ns; # of time steps IMax = " << IMax << endl;
	if (gui->GetBatchOn()==false)
	  cout << "Carriers removed during transport (collected/trapped/out of volume): " << LostCarriers*Precision << endl;
	// gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);
	gui->GetCalculatingLabel()->SetTitle("Done with current calculation, now drawing...");
	//	cout << "Here00" << endl;
	//	gui->GetCalculatingLabel()->SetTitle(ss.str().c_str()); // update progess label title
	if ( gui->GetBatchOn()==false)
	  {

	    //	    if ( gui->GetParticleType() != 4  || gui->GetParticleType() != 5 || gui->GetParticleType() != 9 ) // no plots for alpha
	    if (gui->GetParticleType() <4 || gui->GetParticleType() == 6 ||  gui->GetParticleType() == 8)
	      {
		gui->Getcanvaspc()->Clear();
		//		gui->Getcanvaspc()->Divide(2,1,0.004,0.004);
		gui->Getcanvaspc()->cd(1);
		gPad->SetLogy(0);
		gui->GetEnhist()->SetTitle("Initial # of e/h per micron ");
		gui->GetEnhist()->GetXaxis()->SetTitle("# of e/h per micron");
		//	if (DistHisto == 5)
		// {
		//   gui->GetEnhist()->SetTitle("Initial # of e/h in each 5 micron interval");
		//   gui->GetEnhist()->GetXaxis()->SetTitle("# of e/h in each 5 micron interval");
		// }

		gui->GetEnhist()->GetXaxis()->SetRangeUser(0.,  500.);
		//	GetEnhist()->SetTitle("Average # of e/h per micron");

		gui->GetEnhist()->GetYaxis()->SetTitle("Entries");
		gui->SetHStyle(gui->GetEnhist(), 0.05);

		gui->GetEnhist()->Draw();
		gui->Getcanvaspc()->Update();
	      }


	    // return;

	  }

	//	cout << "Here01" << endl;

	//scale gain value

	//	if ( gui->GetConstQFlag() && !gui->GetUniformQFlag())

	//{
	if( gui->CallGetDetType() == 0 ||  gui->CallGetDetType() == 2)
	      {
		Pair = gui->GetChargeEntry();
		//LaserPairsPerMicron;
		if (gui->GetParticleType() ==  6 || gui->GetParticleType() == 8 ) Pair = gui->GetChargeEntry();
	      }
	    else
	      {
		Pair = 36;
	      }
	    ChargeScale = 1;
	    if (gui->GetParticleType() ==  2 || gui->GetParticleType() ==  1) // to be sure there is no timewalk due to amplitude fluctuations (was &&: always false)
	      {
		QAverage = gui->GetNumberP()*ECHARGE*float (Pair*pot.GetYMAX()*pot.GetBinSizey()/cos(TMath::Pi()/180*gui->GetAngle()) );
		ChargeScale = fabs(QAverage/(qe+qh));
	      }
	    // cout  << QAverage << " Qtot = " << qtot << " Qe = " << qe << " Qh = " << qh << " Qe + Qh = " << qe+qh  <<" qeg = " << qeg << " " << qhg << endl;
	    //	    GainScale =  (gui->GetYGain()-1.)/( (float) (qtot/(ChargeScale*(qe+qh))-1.);
	    if ( fabs((qtot/(qe+qh))-1.) < 0.1)  GainScale =  1;
	    else 	    GainScale =  (gui->GetYGain()-1.)/( (float) (qtot/(qe+qh))-1.);

	    if (!gui->GetForceGain())
	      {
		GainScale = 1;
	      }
	    //	if (gui->CallSetPart() != 1)
	// {
	//   ChargeScale = 1;
	//  }



	    //	    cout << "Here1" << endl;
	    if (gui->GetForceGain())
	      {
		cout << "Forced gain: Gain in simulation = " << qtot/(qe+qh)  <<  " Gain after corrections  = " << GainScale*(qeg+qhg)/(qe+qh)+1 << " Gain requested = "<< gui->GetYGain()  << endl;
		//				std::stringstream s3;
		s3.str("");
		s3 << "Un-forced Gain = "<<  qtot/(qe+qh) ;
		//	TLatex l;
		if (!gui->GetLess2DPlot())
		  {
		    gui->Getcanvasp()->cd();
		    l.DrawLatex( 20, gui->GetYMax()/3 ,s3.str().c_str());
		    gui->Getcanvasp()->Update();
		  }
	      }

	    else
	      {
		cout << "Gain in simulation = " << qtot/(qe+qh)  << endl;
		//cout <<  ss.str() << endl;
		//		    string text = "Time = "+ std::to_string (i*TIMEUNIT*1E9) + " [ns]" ;


		s3.str("");
		s3 << " Gain = "<< setprecision(3) << qtot/(qe+qh) ;
		// TLatex l;
		s4.str("");
		s4 << " Q = "<< setprecision(3) << qtot*1e15 << " [fC]" ;
		if (!gui->GetLess2DPlot())
		  {
		    gui->Getcanvasp()->cd();
		    l.DrawLatex( 20, gui->GetYMax()/3 ,s3.str().c_str());
		    l4.DrawLatex( 20, gui->GetYMax()/4 ,s4.str().c_str());
		    gui->Getcanvasp()->Update();
		  }
	      }

	    //	    cout << "Here2" << endl;
	    qe=0;
	qh = 0;
	qeh = 0;
	qeg = 0;
	qhg = 0;
	qehg = 0;
	qetot = 0;
	qhtot = 0;
	qtot = 0;


	for (int i=0;i<IMax+1;i++)
	  {
	    ieQ[i] = ie[i]*ChargeScale;
	    ihQ[i] = ih[i]*ChargeScale;
	    iegQ[i] =ieg[i]*GainScale*ChargeScale;
	    ihgQ[i] =ihg[i]*GainScale*ChargeScale;
	    itotQ[i]=ieQ[i]+ihQ[i]+iegQ[i]+ihgQ[i];

	    itot[i] = 0;
	    ie[i] = 0;
	    ih[i] = 0;
	    ieg[i] = 0;
	    ihg[i] = 0;

	  }



      	// The current is measured in very small time steps (0.1 ps),
	//  we don't need such a fine grain after the calculation

	MinTStep = max(2E-12,TIMEUNIT);  // let's use 2 ps as minimum time step
	UnderSampling = MinTStep/TIMEUNIT;
	cout << "Undersampling for display = " <<  UnderSampling << endl;
	TIMEUNIT *= UnderSampling;
	i = 0;

	for (int j=0;j<IMax+1;j+=UnderSampling)
	  {

	    itot[i] = itotQ[j];
	    ie[i] = ieQ[j];
	    ih[i] = ihQ[j];
	    ieg[i] = iegQ[j];
	    ihg[i] = ihgQ[j];

	    itotQ[i] = itot[i];
	    ieQ[i] = ie[i];
	    ihQ[i] = ih[i];
	    iegQ[i] = ieg[i];
	    ihgQ[i] = ihg[i];

	    //	    cout << itot[i] << i*TIMEUNIT << endl;

	    ietot[i]=ie[i]+ieg[i];
	    ihtot[i]=ih[i]+ihg[i];
	    qe+=ie[i]*TIMEUNIT;			// sum up collected charge due to electrons motion
	    qh+=ih[i]*TIMEUNIT;			// sum up collected charge due to holes motion
	    qeh+=(ie[i]+ih[i])*TIMEUNIT;
	    qeg+=ieg[i]*TIMEUNIT;			// sum up collected charge due to electrons motion
	    qhg+=ihg[i]*TIMEUNIT;			// sum up collected charge due to gain holes motion
	    qehg+=(ieg[i]+ihg[i])*TIMEUNIT;
	    qetot+=ietot[i]*TIMEUNIT;
	    qhtot+=ihtot[i]*TIMEUNIT;
	    qtot+=itot[i]*TIMEUNIT;		// sum up total collected charge
	    qtot_sh[i] = qtot;
	    if (fabs(itot[i]) > itot_max) itot_max = fabs(itot[i]);


	    i++;
	  }

	IMax = IMax/UnderSampling;
	//	IMax =TMath::Min((int) (IMax+3.*tau/TIMEUNIT), TMAX); // It's an integer


 CALIB:
	if (gui->GetCalibFlag())
	  {
	    UnderSampling = 20;
	    int j = 0;
	    qtot = 0;
	    for (int i=0; i<(2. + gui->GetCalibEntry())*1E9/TIMEUNIT;i+=UnderSampling)
	      {
		if (i*(TIMEUNIT*1e9)<1.)
		  itot[j]=0;
		else if (i*(TIMEUNIT*1e9)<1.+gui->GetCalibEntry())
		    itot[j]=1e-6;
		else if  (i*(TIMEUNIT*1e9)>=1.+gui->GetCalibEntry() && i*(TIMEUNIT*1e9)<2.+gui->GetCalibEntry() )
		  {
		    itot[j]=0;
		  }
		else
		  {
		    itot[j]=0;
		    IMax = j;
		    break;
		  }
		qtot+=itot[j]*TIMEUNIT*UnderSampling;		// sum up total collected charge
		qtot_sh[j] = qtot;
		j++;

	      }
	    itot_max = 1e-6;
	    //IMax =TMAX; // It's an integer
	    TIMEUNIT *= UnderSampling;

	    TimeMax = IMax*TIMEUNIT; //It's a time
	    ss.str("");
	    ss << " Done: Current pulse is "<< gui->GetCalibEntry() << " ns long " ;
	    gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);
	    //	gui->GetCalculatingLabel()->SetTitle("Done.");
	    gui->GetCalculatingLabel()->SetTitle(ss.str().c_str()); // update progess label title

	  }



	if (gui->GetAC())
	  {

	    qe=0;
	    qh = 0;
	    qeh = 0;
	    qeg = 0;
	    qhg = 0;
	    qehg = 0;
	    qetot = 0;
	    qhtot = 0;
	    qtot = 0;

	    const_tauRSD = 3;


	    //tau_RSD = 1.0e-9*(RSDC1*pow(gui->GetSWidth(),2)+RSDC2);

	    //
	    //else
	    tau_RSD = 3E-9;

	    // cout << "AC RC time constant = " <<  tau_RSD*1E9 << " [ns] LDET = " << gui->GetLDet() << endl;
	    if (gui->GetLDet() >0 && gui->GetLDet()<100) tau_RSD = gui->GetLDet()*1E-9;
	    cout << "AC RC time constant = " <<  tau_RSD*1E9 << " [ns]" << endl;

	    // exp(-k*dt/tau) computed as a running product r^k (r = exp(-dt/tau)):
	    // same math, but 1 multiplication instead of 5 exp() per iteration
	    // of this O(N^2) convolution
	    const double rExpRSD = TMath::Exp(-TIMEUNIT/(tau_RSD));
	    for (int i=0;i<IMax-1;i++)
	      {
		double eExpRSD = 1.0;	// = exp(-k*dt/tau) at k=0
		for(int k=0;k<min(int (IMax+const_tauRSD*tau_RSD/TIMEUNIT), int (TMAX))-i;k++)
		  {

		    itot[i+k] +=    -itotQ[i]*TIMEUNIT/(tau_RSD)*eExpRSD;
		    ie[i+k] +=    -ieQ[i]*TIMEUNIT/(tau_RSD)*eExpRSD;
		    ieg[i+k] +=    -iegQ[i]*TIMEUNIT/(tau_RSD)*eExpRSD;
		    ih[i+k] +=    -ihQ[i]*TIMEUNIT/(tau_RSD)*eExpRSD;
		    ihg[i+k] +=    -ihgQ[i]*TIMEUNIT/(tau_RSD)*eExpRSD;

		    eExpRSD *= rExpRSD;
		  }
	      }

	    IMax = min(int(IMax+const_tauRSD*tau_RSD/TIMEUNIT), int (TMAX)); // Maximum number of bins for electronics (limited at 30 ns)
	     for (int i=0;i<IMax-1;i++)
	      {
		ietot[i]=ie[i]+ieg[i];
		ihtot[i]=ih[i]+ihg[i];
		qe+=ie[i]*TIMEUNIT;			// sum up collected charge due to electrons motion
		qh+=ih[i]*TIMEUNIT;			// sum up collected charge due to holes motion
		qeh+=(ie[i]+ih[i])*TIMEUNIT;
		qeg+=ieg[i]*TIMEUNIT;			// sum up collected charge due to electrons motion
		qhg+=ihg[i]*TIMEUNIT;			// sum up collected charge due to gain holes motion
		qehg+=(ieg[i]+ihg[i])*TIMEUNIT;
		qetot+=ietot[i]*TIMEUNIT;
		qhtot+=ihtot[i]*TIMEUNIT;
		qtot+=itot[i]*TIMEUNIT;		// sum up total collected charge
		qtot_sh[i] = qtot;
		if (fabs(itot[i]) > itot_max) itot_max = fabs(itot[i]);

	      }


	  }




	//	cout  << "Qtot = " << qtot << " Qe = " << qe << " Qh = " << qh << " Qe + Qh = " << qe+qh  <<" qeg = " << qeg << " " << qhg << endl;

	IMaxSh = min( int(IMax+IintTime), int(TIMEMAX)); // Maximum number of bins for electronics (limited at 30 ns)
	TimeMax = IMax*TIMEUNIT; //It's a time


	cout << "Integral of current: " << qtot*1e15 << " [fC] " << endl;
	double* q; 				// x coordinate for graph Current(time)
	q = new double[IMax]; 		// allocate memory
	for(int k=0;k<IMax;k++)  q[k]=TIMEUNIT*(double)k; // set t coordinate

	double* qSh = 0; 	      	// x coordinate for graph Current(time)
	double* qSh_Norm_sh = 0; 	      	// x coordinate for graph Current(time)
	double* qSh_Norm_BB = 0; 	      	// x coordinate for graph Current(time)
	double *ShaperOut_Q= 0;
	double *ShaperOut_V = 0;
	double *PreAmp_Q = 0;
	double *ShaperOut_der = 0;
	double *BBGraph_der = 0;
	double *Iout = 0 ;
	double *Vout_scope = 0;
	double *Iout_C50 = 0;
	double *Iout_CSA = 0;

	double *Iout_BB_RC = 0;
	double *CSAOut = 0;
	float MaxOsc = 0;
	float MinOsc = 0;
	float MaxElec = 0;
	float MinElec = 0;
	int NMax_sh = 0;
	int Nmin_sh = 0;
	// int NMax_sc = 0;
	int NMax_BB = 0;
	int NMax04_BB = 0;
	int Nmin04_BB = 0;
	int Nmin_BB = 0;



	//oscilloscope loop
	//	double CSATransImp = 22.2e15; //Transimpedance amplifier 0.5*4 mV/fC

	if (gui->GetOscOn()==true)  //if scope=on,
	  {

	    gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);
	    gui->GetCalculatingLabel()->SetTitle("Calculating electronic response...");




	    //	    cout << "Imax = " << IMax*TIMEUNIT*1e9  << " IintTime = " <<  IintTime*TIMEUNIT*1e9  << " [ns] " << endl;

	    cout << "Maximum number of time steps = " << IMaxSh << " for a total simulation time of = " <<  IMaxSh*TIMEUNIT*1e9 << " [ns] " << endl;

	    qSh = new double[IMaxSh]; 		// allocate memory
	    qSh_Norm_sh = new double[IMaxSh]; 		// allocate memory
	    qSh_Norm_BB = new double[IMaxSh]; 		// allocate memory
	    ShaperOut_Q=new double[IMaxSh];//output voltage
	    ShaperOut_V=new double[IMaxSh];//output voltage
	    PreAmp_Q=new double[IMaxSh];//output voltage
	    ShaperOut_der=new double[IMaxSh];//output voltage
	    BBGraph_der=new double[IMaxSh];//output voltage
	    Iout=new double[IMaxSh];//output voltage
	    Vout_scope=new double[IMaxSh];//output voltage
	    Iout_C50=new double[IMaxSh];//output voltage
	    Iout_BB_RC=new double[IMaxSh];//output voltage
	    Iout_CSA=new double[IMaxSh];//output voltage
	    CSAOut=new double[IMaxSh];//output voltage

	    //	    cout << "pippo1" <<endl;

	    for(int k=0;k<IMaxSh;k++)
	      {
		qSh[k]=TIMEUNIT*(double)k; // set t coordinate
		ShaperOut_Q[k]=0.0;
		ShaperOut_V[k]=0.0;
		PreAmp_Q[k]=0.0;
		ShaperOut_der[k]=0.0;
		BBGraph_der[k]=0.0;
		Vout_scope[k]=0.0;
		Iout_C50[k]=0.0;
		Iout_CSA[k]=0.0;
		Iout_BB_RC[k]=0.0;
		Iout[k]=0.0;
		if ( (k<IMax && fabs(qtot_sh[k])>0) || ((k<IMax && fabs(qtot_sh[k])>=0) && gui->GetCalibFlag()))  CSAOut[k]=fabs(qtot_sh[k])*1e15;
		else   CSAOut[k] = fabs(qtot)*1e15;
	      }

	    cout << "Starting simulation of electronics" <<endl;
	    int Step =  1;
	    // if ( IMaxSh > 5000) Step =  IMaxSh/5000;
	    //   cout << "TIMEUNIT = " << TIMEUNIT*1e12 << " [ps] " << " Electronic current calculated in step of = " << Step*TIMEUNIT*1e12 << " [ps] " << endl;
	    // cout << " Steps = " << Step*TIMEUNIT << " " << tau_BB_RC << " " << (int) 3.*(tau_BB_RC)/TIMEUNIT << endl;
	    //if ( Step*TIMEUNIT > tau_BB_RC/25.) Step = (tau_BB_RC)/(25*TIMEUNIT);
	    // cout << " BB RC = " << tau_BB_RC << endl;
	    cout << "TIMEUNIT = " << TIMEUNIT*1e12 << " [ps] " << " Electronic current calculated in step of = " << Step*TIMEUNIT*1e12 << " [ps] " << endl;
	    int DStep = Step;
	    double tr = 5.6E-9 ;
	    double til = 1.8E-9 ;
	    double tac = 47.E-9 ;
	    //    double tau = 0;
	    double tt = 0;
	    float Qdif_Shaper = 0;

	    for (int i=0;i<IMaxSh-Step;i+=Step)
	      {


		if (i>0 && i< IMax-Step)
		  {

		    PreAmp_Q[i] = 0;
		    for ( int il = i; il<i+Step; il++)
		      {
			PreAmp_Q[i] += itot[il]*TIMEUNIT;
		      }
		  }

		else if (i != 0)
		  {
		    PreAmp_Q[i] = 0;
		  }

		// Iout_temp reproduces correctly Speiler pag 127//
	      }


	    //  cout << __LINE__<<endl;

	    // Running-product exponentials: exp(-ll*dt/tau) is computed as r^ll with
	    // r = exp(-dt/tau) constant. Same math, but it replaces the 3-6 exp()
	    // calls per (i,ll) pair of this O(N^2) convolution with one
	    // multiplication each -- this loop dominated the electronics time.
	    const bool useNA62  = gui->GetNA62On();
	    const bool useSCCSA = gui->GetSC_CSAOn();
	    if (useSCCSA) //FAST3: same constants the branch below used to set at every iteration
	      {
		tr = TauRise_CSA*2.2; // Combination of SCA and RC//  TRiseSCA; // 1.5E-9 ;
		til = TFallSCA;//  .8E-9 ;
		tac = 12.E-9 ; // RC of the AC discharge
	      }
	    const double rExp_scope = TMath::Exp(-TIMEUNIT*Step/tau_scope);
	    const double rExp_BBA   = TMath::Exp(-TIMEUNIT*Step/tau_BBA);
	    const double rExp_CSA   = TMath::Exp(-TIMEUNIT*Step/tau_CSA_RC);
	    const double rExp_fall  = TMath::Exp(-TIMEUNIT*Step/TauFall);
	    const double rExp_rise  = TMath::Exp(-TIMEUNIT*Step/TauRise_CSA);
	    const double rExp_tac   = TMath::Exp(-TIMEUNIT*Step/tac);
	    const double rExp_tr    = TMath::Exp(-TIMEUNIT*Step/tr);
	    const double rExp_til   = TMath::Exp(-TIMEUNIT*Step/til);

	    for (int i=0;i<IMaxSh-1;i+=Step)
	      {
		if (i >= Step)
		  {
		    Qdif_Shaper  = PreAmp_Q[i];
		  }
		else
		  {
		    Qdif_Shaper  = 0;
		    // Qdif  = 0;
		  }

		if (Qdif_Shaper != 0)
		  {
		  // values of the exponentials at ll=0 (exp(tau/x) = 1 since tau=0)
		  double eExp_scope = 1.0, eExp_BBA = 1.0, eExp_CSA = 1.0;
		  double eExp_fall = 1.0, eExp_rise = 1.0;
		  double eExp_tac = TMath::Exp(tau/tac), eExp_tr = TMath::Exp(tau/tr), eExp_til = TMath::Exp(tau/til);
		  for (int ll = 0; ll<IMaxSh-i;ll+=Step)  // valid only up to IMaxSh
		 {

		   Iout_C50[i+ll]   += (Qdif_Shaper)/tau_scope*eExp_scope; //Input current  on the scope, convolution with BW
		   Iout_BB_RC[i+ll] += (Qdif_Shaper)/tau_BBA*eExp_BBA; //Input current to the BBA, convolution with BW
		   Iout_CSA[i+ll]   += (Qdif_Shaper)/tau_CSA_RC*eExp_CSA; //Input current  on the scope, convolution with BW


		   Vout_scope[i+ll] = 50*Iout_C50[i+ll]; // Output Voltage Scope,
		   // BBGraph[i+ll] = 1e+3*BBImp*BBGain*Iout_BB_RC[i+ll]; // Output Voltage BBA
		   BBGraph[i+ll] = 1e+3*BBGain*Iout_BB_RC[i+ll]; // Output Voltage BBA

		   // saturation of pre-amp output
		   if ( fabs(BBGraph[i+ll])>800)  BBGraph[i+ll] = 800*BBGraph[i+ll]/fabs(BBGraph[i+ll]);
		    //
		    if (useNA62)
		      {

		    // FNA62

			  tt = ll*TIMEUNIT;
			  //  tau = 0;
			  ShaperOut_Q[i+ll] += Iout_CSA[i]*(-1.*tac * tr)*(eExp_CSA/tau_CSA_RC)
			    * ( ((-1. * eExp_tac * tac) / (pow((tac-til),2.) * (tac -tr)))+((eExp_tr * tr) / (pow((til-tr),2.) * (tac -tr))) +
				((eExp_til * (pow(til,3.) + (tt-tau)*(tac-til)*(til-tr) -tac*til*tr)) / (pow((tac - til),2.) * til*pow((til - tr),2.))) ) ;
			}
		    else if (useSCCSA) //FAST3
		      {
			tt = ll*TIMEUNIT;
			// there is a 2.3 fudge factor to obtain the correct mV/fQ

			ShaperOut_Q[i+ll] += 2.3*Iout_CSA[i]*TIMEUNIT*Step*(1.*tac * tr)
			  * ( ((-1. * eExp_tac * tac) / (pow((tac-til),2.) * (tac -tr)))+((eExp_tr * tr) / (pow((til-tr),2.) * (tac -tr))) +
			      ((eExp_til * (pow(til,3.) + (tt-tau)*(tac-til)*(til-tr) -tac*til*tr)) / (pow((tac - til),2.) * til*pow((til - tr),2.))) ) ;
		      }

		    else
		      {
			ShaperOut_Q[i+ll] += 2.3*TauFall/(TauFall-TauRise_CSA)*Iout_CSA[i]*TIMEUNIT*Step*
			  (eExp_fall-eExp_rise); // [Q] HS eq 4.3 This is the shaper

						 // ShaperOut_V[i+ll] += CSATransImp*1e15*TauFall/(TauFall-TauRise_CSA)*Qdif_Shaper*
						 //			(TMath::Exp(-ll*TIMEUNIT/TauFall)-TMath::Exp(-ll*TIMEUNIT/TauRise_CSA)); // [R*Q/t] HS eq 4.3 This is the shaper
		      }

		   // advance the running products to the next ll
		   eExp_scope *= rExp_scope; eExp_BBA *= rExp_BBA; eExp_CSA *= rExp_CSA;
		   eExp_fall  *= rExp_fall;  eExp_rise *= rExp_rise;
		   eExp_tac   *= rExp_tac;   eExp_tr   *= rExp_tr;   eExp_til *= rExp_til;
		 }
		  }

		if (fabs(ShaperOut_Q[i])>fabs(sh_max))
		  {
		    sh_max = ShaperOut_Q[i];
		  }
		//		if (i <10000) cout << i << " scopE " << Iout_C50[i] <<  " AMPl " << Iout_BB_RC[i] << endl;

	      }


	    // qtot = total charge, Qfrac = charge that goes to the CSA, it depends on the sensors capacitance
	    //	    double Ci = TOFFEE_gain*TOFFEE_Cf; // 70 fF feedback
	    //  double Qfrac = 1./(1.+ gui->GetCDet()*1E-12/Ci);
	    //	    if (gui->GetSC_CSAOn())
	      for (int i=0;i<IMaxSh;i+=Step)
		{


		  ShaperOut_V[i] = ShaperOut_Q[i]*CSATransImp*1e15;//*qtot/sh_max; // [mV/Q*Q]
		  //  else
		  //	 ShaperOut_V[i] = ShaperOut_Q[i]*CSATransImp*1e15;// *qtot*Qfrac/sh_max; // [mV/fQ *Q/Q]


		  //cout << ShaperOut_V[i] << endl;
		}
	    //	    cout << "Fill in interpolation " << endl;

	    Iout_max_Scope = 0;
	    sh_max = 0.;

	    for (int i=Step;i<IMaxSh-2*Step;i+=Step)
	      {

		for (int ml = 0;ml<Step;ml++)
		  if(i>ml)
		    {
		      Vout_scope[i-ml] = Vout_scope[i]-ml*(Vout_scope[i]-Vout_scope[i-Step])/Step;
		      ShaperOut_V[i-ml] = ShaperOut_V[i]-ml*(ShaperOut_V[i]-ShaperOut_V[i-Step])/Step;
		      CSAOut[i-ml] = CSAOut[i]-ml*(CSAOut[i]-CSAOut[i-Step])/Step;
		      BBGraph[i-ml] = BBGraph[i]-ml*(BBGraph[i]-BBGraph[i-Step])/Step;
		    }

	    //

		//		if (fabs(CSAOut[i])>fabs(csa_max))  csa_max = CSAOut[i];

		if (ShaperOut_V[i]> sh_max)
		  {
		    sh_max = ShaperOut_V[i];
		    NMax_sh = i;
		  }

		if ( ShaperOut_V[i] < sh_min)
		  {
		    sh_min = ShaperOut_V[i];
		    Nmin_sh = i;
		  }
		if (fabs(Vout_scope[i]) > Iout_max_Scope)
		  {
		    Iout_max_Scope = fabs(Vout_scope[i]);
		    // NMax_sc = i;
		  }

		if (BBGraph[i] > BBout_max )
		  {
		    //		    BBout_max = fabs(BBGraph[i]);
		    BBout_max = BBGraph[i];
		    NMax_BB = i;
		    if (i*TIMEUNIT*1e9>0.37 && i*TIMEUNIT*1e9<0.4)
		      {
			BBout04_max = (BBGraph[i]);
			NMax04_BB = i;
			//    cout << Iout04 << " " << NMax04_BB << endl;
		      }
		  }


		if (BBGraph[i] < BBout_min)
		  {
		    BBout_min = BBGraph[i];
		    Nmin_BB = i;
		    if (i*TIMEUNIT*1e9>0.37 && i*TIMEUNIT*1e9<0.4)
		      {
			BBout04_min = BBGraph[i];
			Nmin04_BB = i;
			//    cout << Iout04 << " " << NMax04_BB << endl;
		      }
		  }


	      } // end interpolation

	    int t_sys10 =0;
	    int t_sys90 =0;
	    int t_scope10 =0;
	    int t_scope90 =0;

	    float OscArea = 0;
	    float Iout_max_System = 0;
	    //	    cout << itot_max << " scope " << Iout_max_Scope << endl;
	    for (int io =0 ; io<IMaxSh/2-2*DStep ; io++)  // the maximim is within the first half Imax_sh
	      {

		VoscGraph[io] = Vout_scope[io]*(itot_max/Iout_max_Scope);	// This is a voltage
		OscArea +=Vout_scope[io];
		if (fabs(Iout[io])>fabs(Iout_max_System))
		  {
		    Iout_max_System=Iout[io];
		    // NIsysMax = io;
		  }
		if (io>0 && io<=DStep)
		  {
		    ShaperOut_der[io] = (ShaperOut_V[io]-ShaperOut_V[0])/(1e9*TIMEUNIT*(io)); //[mV/ns]
		    BBGraph_der[io] = (BBGraph[io]-BBGraph[0])/(1e9*TIMEUNIT*(io)); //[mV/ns]
		  }
		    if (io>DStep)
		  {
		    ShaperOut_der[io] = (ShaperOut_V[io+DStep]-ShaperOut_V[io-DStep])/(1e9*TIMEUNIT*2*DStep); //[mV/ns]
		    BBGraph_der[io] = (BBGraph[io+DStep]-BBGraph[io-DStep])/(1e9*TIMEUNIT*2*DStep); //[mV/ns]
		    //		    cout << " io " << io << " BBGraph_der[io] " << BBGraph_der[io]<<  endl;

		    if (ShaperOut_der[2*Step]*ShaperOut_der[io]>0) // check only up to the maximum/minimum
		      {

			if (ShaperOut_der[io]> sh_der_max)
			  {
			    sh_der_max = ShaperOut_der[io];
			    Nsh_der_max = io;
			    //	    cout << "  Maximum index at = " << io << " " << ShaperOut_der[io] << endl;
			  }
			if (ShaperOut_der[io]< sh_der_min)
			  {
			    sh_der_min = ShaperOut_der[io];
			  }
		      }
		    //   cout <<  " sh_der_max " << sh_der_max <<   " sh_der_min " << sh_der_min << endl;
		    if (BBGraph_der[2*Step]*BBGraph_der[io]>0) // check only up to the maximum/minimum
		      {
			if (BBGraph_der[io] > BBGraph_der_max )
			  {
			    BBGraph_der_max = BBGraph_der[io];
			    NBB_der_max = io;
			  }
			if (BBGraph_der[io] < BBGraph_der_min )
			  {
			    BBGraph_der_min = BBGraph_der[io];
			    NBB_der_min = io;

			  }
		      }
		    //cout <<  " BBGraph_der_max " << BBGraph_der_max <<   " BBGraph_der_min " << BBGraph_der_min << endl;
		  }

	      }
	    for (int io = 0; io<Nsh_der_max ; io++)
	      {

		if (fabs(Iout[io])>fabs(0.1*Iout_max_System) && t_sys10 == 0) t_sys10 = io;
		if (fabs(Iout[io])>fabs(0.9*Iout_max_System) && t_sys90 == 0) t_sys90 = io;
		if (fabs(Vout_scope[io])>fabs(0.1*Iout_max_Scope) && t_scope10 == 0) t_scope10 = io;
		if (fabs(Vout_scope[io])>fabs(0.9*Iout_max_Scope) && t_scope90 == 0) t_scope90 = io;
	      }

	    //	    float BBTr =  0.35/2.5;
	    //	    float TotTr =  1e9*TIMEUNIT*(t_scope90-t_scope10);
	    // float SysTr =  1e9*TIMEUNIT*(t_sys90-t_sys10);
	    // float SysTau =  SysTr/2.2;
	    // float SysBW =  0.35/SysTr;


	    //	    cout << BB_Noise << " " << NMax04_BB << " " << BBout04 << endl;

	    float CSA_dVdt =  (fabs(sh_max)> fabs(sh_min))?  sh_max/(NMax_sh*TIMEUNIT*1e9) :  sh_min/(Nmin_sh*TIMEUNIT*1e9);
	    float BB_dVdt = (fabs(BBout_max)> fabs(BBout_min)) ?  BBout_max/(NMax_BB*TIMEUNIT*1e9) :  BBout_min/(Nmin_BB*TIMEUNIT*1e9);
	    float BB04_dVdt = (fabs(BBout04_max)> fabs(BBout04_min)) ?  BBout04_max/(NMax04_BB*TIMEUNIT*1e9) :  BBout04_min/(Nmin04_BB*TIMEUNIT*1e9);
	    float BBJitter =  fabs(BB_Noise/BB04_dVdt);
	    //	    cout << BBout_max << " " << NMax_BB << " " << BBout04 << endl;
	    // cout << BBout_min << " " << Nmin_BB << " " << BBout04 << endl;

	    OscArea *=TIMEUNIT;

	    cout << "Oscilloscope Signal Area = " << fabs(OscArea*1e12) <<  " [pVs] " << endl;
	    cout << "Integral Oscilloscope current = " << OscArea/50*1e15 <<  " [fC] "  << endl;
	    // cout << "Preamp. Current Rise time 10%-90% (R = 50 Ohm)  = " << SysTr <<  " [ns] " << endl;
	    // cout << "System Rise tau : predicted (from R = 50 * C) = "<< tau_C50*1e9 << " simulated = " << SysTau <<  " [ns] " << endl;
	    // cout << "Scope Rise time  10%-90% (RC+BW)  = " << TotTr <<  " [ns] " << endl;
	    //	    cout << "Optimized Jitter  2 mV*sqrt(BB Tr)/sqrt(Sys Tr)/dV/dt = " << OPJitter <<  " [ns] " << endl;


	    if (bStop==true)
	      {
		cout<<"Exiting currents calculation"<<endl;
		return;
	      }
	    TRandom3 r;
	    // std::time_t t = std::time(0);  // t is an integer type
	    //time_t t = time(0);  // t is an integer type
	    // int t = GetTime();  // t is an integer type
	    // time = new TDatime();
	    // xi = new TRandom3(time->TDatime::GetTime());  //seed = current time

	    r.SetSeed(0);	// unique random seed (this line used to read 'time' after it was deleted)


	    float CSA_Vt80 = 0;
	    float CSA_Vt20 = 0;
	    float CSA_t10 = 0;
	    float CSA_t20 = 0;
	    float CSA_t80 = 0;
	    float CSA_t90 = 0;
	    float CSA_t50_rise = 0;
	    float CSA_t50_fall = 0;


	    float BB_Vt80 = 0;
	    float BB_Vt20 = 0;
	    float BB_Vt90 = 0;
	    float BB_Vt10 = 0;
	    float BB_t80 = 0;
	    float BB_t20 = 0;
	    float BB_t50_rise = 0;
	    float BB_t50_fall = 0;
	    float BB_t10 = 0;
	    float BB_t90 = 0;




	    double BBx1 = 0;
	    double BBx2 = 0;

	    double CSAx1 = 0;
	    double CSAx2 = 0;

	    BBx1 = r.Gaus()*BB_Noise;
	    BBx2 = r.Gaus()*BB_Noise;
	    CSAx1 = r.Gaus()*CSA_Noise;
	    CSAx2 = r.Gaus()*CSA_Noise;

	    // cout << "Noise CSA = " << CSAx1 << " , " <<CSAx2 << endl;
	    // cout << "Noise BB = " << BBx1 << " , " << BBx2 << endl;
	    float BBArea = 0;
	    float CSAArea = 0;
	    gui->SetCSATVth(0.);
	    gui->SetCSAFTVth(0.);
	    gui->SetBBTVth(0.);
	    gui->SetBBFTVth(0.);
	    NCSA_der0 = (fabs(sh_max)> fabs(sh_min)) ?  NMax_sh:  Nmin_sh;
	    NBB_der0 = (fabs(BBout_max)> fabs(BBout_min) ) ? NMax_BB :  Nmin_BB;


	    //	    if(Nsh_der_min < Nsh_der_max)
	    Der_min = (fabs(BBGraph_der_min)> fabs(sh_der_min) ) ? BBGraph_der_min : sh_der_min ;
	    // else
	    Der_max = (fabs(BBGraph_der_max)> fabs(sh_der_max) ) ? BBGraph_der_max : sh_der_max ;

	    //	    	    cout << "der min = " << Der_min << " Der max = " << Der_max << endl;

	    float CSA_dVdt_atVth = 0;
	    float BB_dVdt_atVth = 0;
	    float CSA_dVdt_at50pc = 0;
	    float CSA_dVdt_at20pc = 0;
	    float BB_dVdt_at20pc = 0;
	    float BB_dVdt_at50pc = 0;
	    float BB_der0 = (fabs(BBout_max)>fabs(BBout_min)) ? BBout_max : BBout_min;
	    float sh_der0 = (fabs(sh_max)>fabs(sh_min)) ? sh_max : sh_min;

	    float BB_derMax =(fabs(BBGraph_der_max)> fabs(BBGraph_der_min) ) ? BBGraph_der_max : BBGraph_der_min ;
	    float NBB_derMax =(fabs(BBGraph_der_max)> fabs(BBGraph_der_min) ) ? NBB_der_max : NBB_der_min ;



	    double BBVth = gui->GetBBVth(); // in mV
	    double CSAVth = gui->GetCSAVth(); // in mV
	    if (BBVth <1) // to use with a CFD
		BBVth *= BB_der0;

	    if (CSAVth <1)
		CSAVth *= sh_der0;

	    cout << "BB Vth = " << BBVth << " mV" << endl;
	    cout << "CSA Vth = " << CSAVth << " mV" << endl;
	    float DT = (TIMEUNIT*1e9*2.*DStep);
	    //   cout << " Dstep " << DStep <<  " totaltime" << totaltime << endl;
	    // cout << " Crash flag 1 "<< endl;
	    //	    for (int i=2*DStep; i<totaltime-2*DStep;i++)
	    for (int i=2*DStep; i<IMaxSh-2*DStep;i++)
	      {

		BBArea +=BBGraph[i]*TIMEUNIT;
		CSAArea +=ShaperOut_V[i]*TIMEUNIT;
		if ((fabs(ShaperOut_V[i])+CSAx1 ) >fabs(CSAVth) && FVTh && i < NCSA_der0-20)
		  {
		    Jitter = 0;
		    FVTh = false;
		    STime = (double) (i)*TIMEUNIT*1e9;  // Hit time
		    float dVdt = fabs(ShaperOut_V[i+DStep]-ShaperOut_V[i-DStep])/DT; //mV/nSec
		    CSA_dVdt_atVth = dVdt; //mV /nSec
		    float Jit =  0;
		    if (dVdt !=0 )
		      {
			Jitter = CSA_Noise/dVdt; // in ns
			Jit  = gRandom->Gaus(0, Jitter);
		      }
		    //    if (dVdt != 0)  Jitter = CSA_Noise/dVdt; // in ns
		    //  cout << " Crash flag 05 "<< endl;
		    gui->SetCSATVth(STime + Jit); // Time of crossing plus noise
		    gui->SetJitter(Jitter);
		  }

		//		cout << " Crash flag 1 "<< endl;
		if ( (fabs(BBGraph[i])+BBx1) > fabs(BBVth) && BBFVTh && i < NBB_der0-5)
		  {

		    BBFVTh = false;
		    STime = (double) i*TIMEUNIT*1e9;
		    float dVdt = fabs((BBGraph[i+DStep]-BBGraph[i-DStep])/DT); //mV/Sec
		    BB_dVdt_atVth = dVdt;
		    //	    cout <<  "i =  " << i << " BBX1 " << BBx1 <<" "  << BBGraph[i+DStep] << " " << BBGraph[i-DStep] << endl;
		    //Here ad Jitter
		    BBJitter = 0;
		    //  float Jit =  0;
		    if (dVdt !=0 )
		      {
			BBJitter = BB_Noise/dVdt; // in ns
			//		Jit  = gRandom->Gaus(0, BBJitter);
		      }
		    //  cout << "Jitter contribution = " << Jit << endl;
		    gui->SetBBJitter(BBJitter);
		    gui->SetBBTVth(STime + BBJitter);
		    // nicolo
		    //  gui->SetCSAFTVth(STime+Jit);

		  }
		if ( (fabs(ShaperOut_V[i])+CSAx2)<fabs(CSAVth) && !FVTh &&  i > NCSA_der0 + 20)
		  {
		    Jitter = 0;
		    float Jit =  0;
		    FVTh = true;
		    float dVdt = fabs(ShaperOut_V[i-DStep]-ShaperOut_V[i+DStep])/DT;
		    STime = (double) (i)*TIMEUNIT*1e9;
		    if (dVdt !=0 )
		      {
			Jitter = CSA_Noise/dVdt; // in ns
			Jit  = gRandom->Gaus(0, Jitter);
		      }
		    gui->SetCSAFTVth(STime+Jit);
		    gui->SetFJitter(Jitter);
		  }

		if ( (fabs(BBGraph[i])+BBx2) <fabs(BBVth) && !BBFVTh &&  i > NBB_der0+20)
		  {
		    BBFVTh = true;
		    STime = (double) i*TIMEUNIT*1e9; //event time
		    float dVdt = fabs((BBGraph[i-DStep]-BBGraph[i+DStep])/DT);
		    float Jit =  0;
		    BBJitter = 0;
		    if (dVdt !=0 )
		      {
			BBJitter = BB_Noise/dVdt; // in ns
			Jit  = gRandom->Gaus(0, BBJitter);
		      }
		    //  cout << "Jitter contribution trailing edge = " << Jit << endl;

		    gui->SetBBFTVth(STime + Jit);
		  }

		if (fabs(ShaperOut_V[i])>0.1*fabs(sh_der0) &&  CSA_t10==0) CSA_t10 =  i*TIMEUNIT*1e9;

		if (fabs(ShaperOut_V[i])>0.2*fabs(sh_der0) &&  CSA_Vt20==0)
		  {
		    CSA_t20 = i*TIMEUNIT*1e9;
		    CSA_Vt20 = ShaperOut_V[i];
		    CSA_dVdt_at20pc =  (ShaperOut_V[i+DStep]-ShaperOut_V[i-DStep])/DT; //mV/nSec
		  }
		if (fabs(ShaperOut_V[i])>0.5*fabs(sh_der0) &&  CSA_dVdt_at50pc==0)
		  {
		    CSA_dVdt_at50pc =  (ShaperOut_V[i+DStep]-ShaperOut_V[i-DStep])/DT; //mV/nSec
		  }
		if (fabs(ShaperOut_V[i])>0.5*fabs(sh_der0) &&   i<NCSA_der0 && CSA_t50_rise  == 0 )
		  {
		    CSA_t50_rise = i*TIMEUNIT*1e9;

		  }
		if (fabs(ShaperOut_V[i])<0.5*fabs(sh_der0) &&   i>NCSA_der0 && CSA_t50_fall  == 0 )
		  {
		    CSA_t50_fall = i*TIMEUNIT*1e9;
		  }




		// cout << " Crash flag 4 "<< endl;

		if (fabs(ShaperOut_V[i])>0.8*fabs(sh_der0) &&  CSA_Vt80==0)
		  {
		    CSA_t80 = i*TIMEUNIT*1e9;
		    CSA_Vt80 = ShaperOut_V[i];
		  }


		if (fabs(ShaperOut_V[i])>0.9*fabs(sh_der0) &&  CSA_t90==0) CSA_t90 =  i*TIMEUNIT*1e9;

		if (fabs(BBGraph[i])>0.2*fabs(BB_der0) &&  BB_Vt20==0)
		  {

		    BB_t20 = i*TIMEUNIT*1e9;
		    BB_Vt20 = BBGraph[i];
		    BB_dVdt_at20pc =  (BBGraph[i+DStep]-BBGraph[i-DStep])/DT; //mV/nSec
		  }
		if (fabs(BBGraph[i])>0.5*fabs(BB_der0) && BB_dVdt_at50pc == 0  )
		  {
		    BB_dVdt_at50pc =  (BBGraph[i+DStep]-BBGraph[i-DStep])/DT; //mV/nSec
		    BB_t50_rise = i*TIMEUNIT*1e9;
		  }
		if (fabs(BBGraph[i])>0.5*fabs(BB_der0) && i<NBB_der0 && BB_t50_rise  == 0  )
		  {
		    BB_t50_rise = i*TIMEUNIT*1e9;

		  }
		if (fabs(BBGraph[i])<0.5*fabs(BB_der0) && i>NBB_der0 && BB_t50_fall  == 0  )
		  {
		    BB_t50_fall = i*TIMEUNIT*1e9;

		  }

		if (fabs(BBGraph[i])>0.8*fabs(BB_der0) &&  BB_Vt80==0)
		  {
		    BB_t80 = i*TIMEUNIT*1e9;
		    BB_Vt80 = BBGraph[i];
		  }
		if (fabs(BBGraph[i])>0.1*fabs(BB_der0) &&  BB_Vt10==0)
		  {
		    BB_t10 = i*TIMEUNIT*1e9;
		    BB_Vt10 = BBGraph[i];
		  }
		if (fabs(BBGraph[i])>0.9*fabs(BB_der0) &&  BB_Vt90==0)
		  {
		    BB_t90 = i*TIMEUNIT*1e9;
		    BB_Vt90 = BBGraph[i];
		  }
		// cout << " Crash flag 5 "<< endl;

	      }
	    //	    cout << " Crash flag 6 "<< endl;
	    float CSA_dVdt20_80 = (CSA_Vt80-CSA_Vt20)/(CSA_t80-CSA_t20);
	    float CSA_t10_90 = (CSA_t90-CSA_t10);
	    float CSA_t20_80 = (CSA_t80-CSA_t20);
	    float BB_dVdt20_80 = (BB_Vt80-BB_Vt20)/(BB_t80-BB_t20);

	    cout << endl;
	    cout << "Charge Sensitive Amplifier:" << endl;
	    cout << "CSA+Det tau = " << tau_CSA_RC*1E9 <<  " [ns] " << endl;
	    cout << "CSA+Det BW = " << 0.35/(tau_CSA_RC*1E9)/2.2 <<  " [GHz] " << endl;
	    cout << "CSA dV/dt  = " <<  CSA_dVdt <<  " [mV/ns] " << endl;
	    cout << "CSA dV/dt (80-20)% = " <<  CSA_dVdt20_80 << " [mV/ns]" << endl;
	    cout << "CSA dV/dt at Vth Crossing = " <<  CSA_dVdt_atVth << " [mV/ns] (including the effect of noise)" << endl;
	    cout << "CSA dV/dt at 20%  = " <<    CSA_dVdt_at20pc << " [mV/ns]" << endl;
	    cout << "CSA dV/dt at 50%  = " <<    CSA_dVdt_at50pc << " [mV/ns]" << endl;
	    cout << "CSA width at 50% = " <<  CSA_t50_fall - CSA_t50_rise << " [ns]" << endl;
	    cout << "CSA Jitter (80-20)% = " << fabs(CSA_Noise/CSA_dVdt20_80) <<  " [ns] " << endl;
	    cout << "CSA Jitter at Vth = " << fabs(CSA_Noise/CSA_dVdt_atVth) <<  " [ns] " << endl;
	    cout << "CSA VTh Time Crossing =  " << gui->GetCSATVth() <<  " and " << gui->GetCSAFTVth() << " [ns]" << endl;
	    cout << "CSA peak at = " << NCSA_der0*TIMEUNIT*1e9 <<  " [ns]"<< endl;
	    cout << "CSA Maximum = " <<( (fabs(sh_max)> fabs(sh_min)) ?  sh_max:  sh_min) <<  " [mV]"<< endl;
	    cout << "CSA Area = " << fabs(CSAArea*1e9) << " [pVs]" << endl;
	    cout << "CSA measured risetime (20-80 %) = " <<  CSA_t20_80 << " ns" << endl;
	    cout << "CSA measured risetime (10-90 %) = " <<  CSA_t10_90 << " ns" << endl;
	    cout << "CSA design risetime (10-90 %) = " <<  TRiseSCA*1e9 << " ns" << endl;
	    cout << "CSA design falltime (10-90 %) = " << TFallSCA*1e9 << " ns" << endl;
	    cout << "CSA + RC risetime = " << 2.2*TauRise_CSA*1e9 << " ns " << endl;
	    cout << "CSA design Peak Time = " << CSA_Tpeak*1e9 << " ns" << endl;
	    cout << "CSA Ballistic Deficit = " << CSA_BallDef << endl;



	    cout << endl;
	    // cout << "  t50_fall = "<<  BB_t50_fall << endl;
	    // cout << "  t50_rise = "<<  BB_t50_rise << endl;
	    cout << "Trans Impedance Amplifier:" << endl;
	    cout << "TI+Det tau = " << tau_BBA*1E9 <<  " [ns] " << endl;
	    cout << "TI+Det BW = " << 0.35/(tau_BBA*1E9)/2.2 <<  " [GHz] " << endl;
	    cout << "TI dV/dt = " << BB_dVdt <<  " [mV/ns] " << endl;
	    cout << "TI dV/dt (80-20)% = " <<  BB_dVdt20_80 << " [mV/ns]" << endl;
	    cout << "TI dV/dt (t < 0.4 ns) = " << BB04_dVdt <<  " [mV/ns] " << endl;
	    cout << "TI dV/dt at Vth Crossing = " <<  BB_dVdt_atVth << " [mV/ns]  (including the effect of noise)" << endl;
	    cout << "TI dV/dt at 20% = " <<  BB_dVdt_at20pc << " [mV/ns]" << endl;
	    cout << "TI dV/dt at 50% = " <<  BB_dVdt_at50pc << " [mV/ns]" << endl;
	    cout << "TI width at 50% = " <<  BB_t50_fall - BB_t50_rise << " [ns]" << endl;
	    cout << "TI measured risetime (20-80 %) = " <<  BB_t80-BB_t20 << " ns" << endl;
	    cout << "TI measured risetime (10-90 %) = "<<setprecision(3) <<  BB_t90-BB_t10 << " ns" << endl;
	    cout << "TI Jitter (t < 0.4 ns) = " << fabs(BB_Noise/BB04_dVdt) <<  " [ns] " << endl;
	    cout << "TI Jitter (80-20)% = " << fabs(BB_Noise/BB_dVdt20_80) <<  " [ns] " << endl;
	    cout << "TI Jitter at Vth = " << fabs(BB_Noise/BB_dVdt_atVth) <<  " [ns] " << endl;
	    cout << "TI VTh Time Crossing =  " << gui->GetBBTVth() <<  " and " << gui->GetBBFTVth() << " [ns]" << endl;
	    cout << "TI peak at = " << NBB_der0*TIMEUNIT*1e9 <<  " [ns]"<< endl;
	    cout << "TI Maximum = " << ((fabs(BBout_max)> fabs(BBout_min) ) ? BBout_max :  BBout_min) <<  " [mV]"<< endl;
	    cout << "TI Area = " << fabs(BBArea*1e9) << " [pVs]" << endl;
	    cout << "TI Charge = " << 1000*fabs(BBArea*1e9)/(gui->GetBBGain()) << " [fC]" << endl;
	    cout << "TI Maximun derivative = " << BB_derMax  << " at CFD = " << NBB_derMax/NBB_der0 << endl;

	    //nicolo
	    //	     gui->SetBBTVth(NCSA_der0*TIMEUNIT*1e9);

	  } // end of scope



	for (int io = 0; io<IMax ; io++)
	  {
	    if (gui->GetOscOn()==true)  //if scope=on,
	      if ( VoscGraph[io]> MaxOsc) MaxOsc =  VoscGraph[io];
	    //if ( itotQ[io]> MaxOsc) MaxOsc =  itotQ[io];
	    if ( itot[io]> MaxOsc) MaxOsc =  itot[io];
	    if ( ih[io]> MaxOsc) MaxOsc =  ih[io];
	    if ( ie[io]> MaxOsc) MaxOsc =  ie[io];
	    if ( ihg[io]> MaxOsc) MaxOsc =  ihg[io];
	    if ( ieg[io]> MaxOsc) MaxOsc =  ieg[io];

	    if (gui->GetOscOn()==true)  //if scope=on,
	      if ( VoscGraph[io]< MinOsc) MinOsc =  VoscGraph[io];
	    if ( itot[io]< MinOsc) MinOsc =  itot[io];
	    // if ( itotQ[io]< MinOsc) MinOsc =  itotQ[io];
	    if ( ih[io]< MinOsc) MinOsc =  ih[io];
	    if ( ie[io]< MinOsc) MinOsc =  ie[io];
	    if ( ihg[io]< MinOsc) MinOsc =  ihg[io];
	    if ( ieg[io]< MinOsc) MinOsc =  ieg[io];
	  }


	if ( gui->GetFileNameOn())
	  {

	    Int_t IPrint = 0 ;
	    Int_t PrintFrequency = 0 ;
	    IPrint = (gui->GetOscOn()) ? IMaxSh : IMax;

	    IPrint = (IPrint >TMAX) ? TMAX : IPrint; // At most, print TMAX point

	    PrintFrequency = 1;

	    if (gui->GetPrintSampling() !=0 && gui->GetSampling() !=0)
	      PrintFrequency = (1000./gui->GetPrintSampling())/(gui->GetSampling()*1e12)/UnderSampling;

	    cout << "Saving current each " << (1000/gui->GetPrintSampling()) << " ps; every "<< PrintFrequency << " steps of the simulated current" << endl;


	    for (Int_t i=0;i<IPrint;i++)
	      {
		if (i == 0)
		  {
		    if (gui->GetOscOn()==true)
		      {
			fprintf(pfile,"    x-position,    Angle, \n");
			fprintf(pfile,"     %f    %f  \n", gui->GetXEntry(), gui->GetAngle());
			fprintf(pfile,"    TIME[ns],       Itot[uA],       Ie[uA],       Ih[uA],       Ieg[uA],       Ihg[uA],       BB[mV],       CSA[mV],       Charge[fC]\n");
			fprintf(pfile,"    0.                    0          0                 0            0              0             0              0               0    \n");
			fprintf(pfile,"    5.                    0          0                 0            0              0             0              0               0    \n");
		      }
		    else
		      {
			//			fprintf(pfile,"    x-position,    Angle, \n");
			//fprintf(pfile,"     %f    %f  \n", gui->GetXEntry(), gui->GetAngle());
			//fprintf(pfile,"TIME[ns],     Itot[uA],      Ie[uA],     Ih[uA],      Ieg[uA],      Ihg[uA] \n");
			fprintf(pfile,"    0                    0          0         0            0              0              \n");
			fprintf(pfile,"    5E-9                    0          0        0            0              0                \n");
		      }
		  }
		//	PrintFrequency++;
		if (i % PrintFrequency == 0 )
		  {

		    //  cout << " i PrintFrequency " << i << " " << PrintFrequency << endl;

		    //		    if (gui->GetOscOn()==true) fprintf(pfile,"%E    %E    %E    %E    %E    %E    %E    %E    %E\n",(i+1)*TIMEUNIT*1e9+10.,
		    if (gui->GetOscOn()==true) fprintf(pfile,"%f    %f    %f   %f    %f    %f    %f    %f    %f\n",(i+1)*TIMEUNIT*1e9+5.,
		    				       itot[i]*1e6,ie[i]*1e6,ih[i]*1e6,ieg[i]*1e6,ihg[i]*1e6,
		    			       BBGraph[i],ShaperOut_V[i],CSAOut[i]);
		    //		     else  fprintf(pfile,"%f    %f   %f    %f   %f   %f \n",(i+1)*TIMEUNIT*1E9+5.,itot[i]*1e6,ie[i]*1e6,ih[i]*1e6,ieg[i]*1e6,ihg[i]*1e6);
		    else  fprintf(pfile,"%E    %E    \n",(i+1)*TIMEUNIT+5E-9,itot[i]); //,ie[i],ih[i]*1e6,ieg[i]*1e6,ihg[i]*1e6);
		    //fprintf(pfile,"%E %E\n",(i)*TIMEUNIT+ 2.000000E-11,itot[i]);
		  }
	      }
	    fclose (pfile);
	    //	    goto CLEAN;

	    //	    return;  // when writing out the files, do not plot anything
	  }
	// previous batchon position

	cout << endl;

	if (gui->GetParticleType() != 7 )
	  {
	    cout << "Total number of e-h pair  = " << firstfreeslot/2*Precision << endl;
	    cout << "Total number of e-h pair simulated = " << firstfreeslot/2 << endl;

	    gui->GetMeasEnhist()->Fill(firstfreeslot/2*Precision/(pot.GetYMAX()*pot.GetBinSizey()));
	    gui->SetPairs(firstfreeslot/2*Precision);


	  }
	else
	  cout << "Electronic pulse" << endl;

	cout<<"================================================================="<<endl;

	// Clear the current canvas: the graphs of the previous event carry the
	// kCanDelete bit, so Clear() deletes them (they used to accumulate at
	// every event, a large leak in batch mode).
	gui->Getcurcanvas()->Clear();

	TGraph *gr;
	gr = new TGraph(IMax,q,itot); // Graph for total current
	gr->SetBit(kCanDelete);
	gr->GetXaxis()->SetTitleSize(0.05);		// set title of x-axis
	gr->GetYaxis()->SetTitleSize(0.05);		// set title of x-axis
	gr->GetXaxis()->SetLabelSize(0.045);		// set title of x-axis
	gr->GetYaxis()->SetLabelSize(0.045);		// set title of x-axis
	gr->GetXaxis()->SetTitle("Time [s]");		// set title of x-axis
	gr->GetYaxis()->SetTitle("Current [A]");	// set title of y-axis
	gr->SetLineColor(3);					// set line color to green
	gr->SetTitle(" ");						// set title
	gui->Getcurcanvas()->cd();				// change to canvas
	gr->SetLineWidth(5);
	//	cout << "here1" << endl;
	//	gr->GetXaxis()->SetRangeUser(0,TimeMax*1.1);
	//	    if (gui->GetOscOn()==true)
	// cout << "here2" << endl;
	gr->GetYaxis()->SetRangeUser( MinOsc*1.1, MaxOsc*1.1);
	gui->Getcurcanvas()->cd();				// change to canvas
	gr->Draw("AL");						// draw graph (axis and line)


	TGraph *gr1;				// Graph for current of holes
	gr1 = new TGraph(IMax,q,ih);
	gr1->SetBit(kCanDelete);
	gr1->SetLineColor(4);		// set line color to blue
	gr1->SetLineWidth(2);
	gui->Getcurcanvas()->cd();
	gr1->Draw("L");

	TGraph *gr2;				// Graph for current of electrons
	gr2 = new TGraph(IMax,q,ie);
	gr2->SetBit(kCanDelete);
	gr2->SetLineColor(2);		// set line color to red
	gr2->SetLineWidth(2);
	gui->Getcurcanvas()->cd();
	gr2->Draw("L");


	if (gui->GetGainon()==true)
	  {
	    TGraph *gr3;				// Graph for current of gain electrons
	    gr3 = new TGraph(IMax,q,ieg);
	    gr3->SetBit(kCanDelete);
	    gr3->SetLineColor(6);		// set line color to lightblue
	    gr3->SetLineWidth(2);
	    gui->Getcurcanvas()->cd();
	    gr3->Draw("L");

	    TGraph *gr4;				// Graph for current of gain holes
	    gr4 = new TGraph(IMax,q,ihg);
	    gr4->SetBit(kCanDelete);
	    gr4->SetLineColor(7);		// set line color to purple
	    gr4->SetLineWidth(2);
	    gui->Getcurcanvas()->cd();
	    gr4->Draw("L");

	  }

	if (gui->GetOscOn()==true)
	  {

	    /*	    TGraph *gr20;				// Graph for Current on input impedance
	    gr20 = new TGraph(IMax,q,Iout);
	    gr20->SetLineColor(1);		// set line color to black
	    gr20->SetLineWidth(2);
	    gr20->SetLineStyle(2);
	    gui->Getcurcanvas()->cd();
	    gr20->Draw("L");
	    */


	    TGraph *gr5;				// Graph for output voltage
	    gr5 = new TGraph(IMax,q,VoscGraph);
	    gr5->SetBit(kCanDelete);
	    gui->Getcurcanvas()->cd();
	    gr5->SetLineColor(1);		// set line color to
	    gr5->SetLineWidth(1);
	    gr5->SetLineStyle(1);
	    gr5->Draw("L");


	    //		VoscGraph[io] = Vout_scope[io]*(itot_max/Iout_max_Scope);
	    //		cout <<	"  Iout_max_Scope "  << Iout_max_Scope << " , "<< itot_max << endl;
	    TGaxis* axis = nullptr;
	    float OscScale = Iout_max_Scope;//it is a voltage
	    if (MinOsc>=0 && MaxOsc>0 ) axis = new TGaxis(TimeMax*1.1,0.1*MaxOsc*1.1,TimeMax*1.1,MaxOsc*1.1,
							  0.1*OscScale*1.1,OscScale*1.1,510,"+");
	    //0.1*1e3*OscScale*1.1,1e3*OscScale*1.1,510,"+");

	    if (MinOsc<0 && MaxOsc<=0)
	      axis = new TGaxis(TimeMax*1.1,0.9*MinOsc*1.1 ,TimeMax*1.1,0,
				-0.9*1e3*OscScale*1.1,0,510,"+");

	    if (MinOsc<0 && MaxOsc> 0)
	      {
		if (fabs(MaxOsc)>fabs(MinOsc))
		  axis = new TGaxis(TimeMax*1.1, 0.9*MinOsc*1.1,TimeMax*1.1,MaxOsc*1.1,
				    -0.9*1e3*Iout_max_Scope*fabs(MinOsc/MaxOsc)*1.1*50,1e3*Iout_max_Scope*1.1*50,510,"+");
		else
		  axis = new TGaxis(TimeMax*1.1, 0.9*MinOsc*1.1,TimeMax*1.1,MaxOsc*1.1,
				    -0.9*1e3*Iout_max_Scope*1.1*50,1e3*Iout_max_Scope*fabs(MaxOsc/MinOsc)*1.1*50,510,"+");
	      }

	    //Draw Total current again, to superpose it
	    gui->Getcurcanvas()->cd();
	    //gr->Draw("L");						// draw graph (axis and line)
		if (axis) {  // guard: axis is nullptr if MinOsc/MaxOsc conditions did not match
		  axis->SetBit(kCanDelete); // deleted by the canvas Clear() of the next event
		  axis->SetTitle("Voltage [mV]");
		  axis->SetLabelOffset(0.07);
		  axis->SetTitleOffset(1.35);
		  axis->Draw();
		}
		}

	// Shaper  canvas
	if(gui->GetBatchOn()==false)
	  {

	    if (gui->GetOscOn()==true)
	      {

		gui->Getosccanvas()->Clear();
		gui->Getosccanvas()->Divide(1,2,0.002,0.002);
		gui->Getosccanvas()->Update();
		TGraph *gr6;
		gr6 = new TGraph(IMaxSh,qSh,ShaperOut_V);
		gr6->SetBit(kCanDelete); // deleted by the osccanvas Clear() of the next event
		gr6->SetLineColor(4);					// set  line color to green
		gr6->SetTitle("CSA (blue) and BB Amplifier (red)");						// set title
		gr6->SetLineWidth(3);
		gui->Getosccanvas()->cd(1);
		MaxElec =  (sh_max > BBout_max) ? sh_max : BBout_max;
		MinElec =  (sh_min < BBout_min) ? sh_min : BBout_min;

		gr6->GetYaxis()->SetRangeUser(MinElec*1.1, MaxElec*1.1);

		TGraph *grD;
		grD = new TGraph(IMaxSh,qSh,BBGraph);
		grD->SetBit(kCanDelete);
		grD->SetLineColor(2);		// set line color to
		grD->SetLineWidth(2);
		//		gui->Getosccanvas()->cd(1);

		gr6->Draw("AL");
		gr6->GetXaxis()->SetTitleSize(0.05);		// set title of x-axis
		gr6->GetYaxis()->SetTitleSize(0.05);		// set title of x-axis
		gr6->GetXaxis()->SetLabelSize(0.045);		// set title of x-axis
		gr6->GetYaxis()->SetLabelSize(0.045);		// set title of x-axis

		gr6->GetXaxis()->SetTitle("Time [s]");		// set title of x-axis
		gr6->GetYaxis()->SetTitle("Amplitude [mV]");	// set title of y-axis
		grD->Draw("L");

		//		TGaxis*axis1;
		//axis1 = new TGaxis(IMaxSh*TIMEUNIT*0.8,0.1*sh_max*1.1,IMaxSh*TIMEUNIT*0.8,sh_max*1.1,
		//			 sh_max*0.1*1e-12*CSATransImp/TIMEUNIT*1.1,sh_max*1e-12*CSATransImp/TIMEUNIT*1.1,510,"+");

		// axis1->SetTitle("Voltage [mV]");
		// axis1->SetLabelOffset(0.07);
		// axis1->SetTitleOffset(1.4);
		// axis1->Draw();


		//		gui->Getosccanvas()->cd(2);
		TVirtualPad *c1_1 = gui->Getosccanvas()->cd(2);
		c1_1->Divide(2,1);
		c1_1->cd(1);
		c1_1->cd(1)->SetLeftMargin(.15);
		c1_1->cd(1)->SetRightMargin(.15);
		c1_1->cd(2);
		c1_1->cd(2)->SetLeftMargin(.15);
		c1_1->cd(2)->SetRightMargin(.15);
		c1_1->cd(1);
		//	for(int k=0;k<NCSA_der0;k++) qSh_Norm_sh[k] =qSh[k]/qSh[NCSA_der0]	;
		// for(int k=0;k<NBB_der0;k++) qSh_Norm_BB[k] =qSh[k]/qSh[NBB_der0]	;

		for(int k=0;k<NCSA_der0;k++) qSh_Norm_sh[k] =ShaperOut_V[k]/ShaperOut_V[NCSA_der0]	;
		 for(int k=0;k<NBB_der0;k++) qSh_Norm_BB[k] =BBGraph[k]/BBGraph[NBB_der0]	;


		TGraph *gr7;
		gr7 = new TGraph(NCSA_der0,qSh_Norm_sh,ShaperOut_der);
		//	gr7 = new TGraph(IMax,qSh,CSAOut);
		gr7->SetBit(kCanDelete);
		gr7->SetLineColor(4);					// set line color to green
		gr7->SetTitle("Rising edge derivative");						// set title
		gr7->SetLineWidth(2);
		gr7->GetXaxis()->SetNdivisions(4);
		gr7->GetXaxis()->SetTitle("Amplitude fraction");		// set title of x-axis
		gr7->GetYaxis()->SetTitle("dV/dt [mV/ns]");	// set title of y-axis
		gr7->GetYaxis()->SetTitleOffset(1.5);
		gr7->Draw("AL");
		//gr7->GetXaxis()->SetRangeUser(0.,sh_max);		// set title of x-axis
		gr7->GetYaxis()->SetRangeUser(1.2*Der_min,1.2*Der_max);		// set y range
		//		if (Der_max>0 && Der_max<70 ) gr7->GetYaxis()->SetRangeUser(0,70);		// set y range
		//else if (Der_max<0 && Der_max> -70 ) gr7->GetYaxis()->SetRangeUser(-70,0.);		// set y range
		// else 	 gr7->GetYaxis()->SetRangeUser(1.2*Der_min, 1.2*Der_max);		// set y range
		TGraph *gr71;
		gr71 = new TGraph(NBB_der0,qSh_Norm_BB,BBGraph_der);
		gr71->SetBit(kCanDelete);
		gr71->SetLineColor(2);					// set line color to red
		gr71->SetLineWidth(2);
		gr71->Draw("L");

		//gui->Getosccanvas()->cd(2);
		//		gPad->cd(2);
		c1_1->cd(2);
		TGraph *grSh;
		grSh = new TGraph(IMax,qSh,CSAOut);
		grSh->SetBit(kCanDelete);
		grSh->SetTitle("Charge ");						// set title
		grSh->SetLineColor(3);		// set line color to
		grSh->SetLineWidth(2);
		/*
			grSh->GetXaxis()->SetLabelSize(0.045);		// set title of x-axis
		grSh->GetYaxis()->SetLabelSize(0.045);		// set title of x-axis
		grSh->GetXaxis()->SetTitleSize(0.05);		// set title of x-axis
		grSh->GetYaxis()->SetTitleSize(0.05);		// set title of x-axis
		*/
		grSh->GetXaxis()->SetNdivisions(4);
		grSh->GetXaxis()->SetTitle("Time [s]");		// set title of x-axis
		grSh->GetYaxis()->SetTitleOffset(1.5);
		grSh->GetYaxis()->SetTitle("Charge [fC]");	// set title of y-axis
		grSh->Draw("AL");

		gui->Getosccanvas()->Update();
		/*
		gui->Getosccanvas()->cd(4);
		grD = new TGraph(IMax,q,BBGraph);
		grD->SetTitle("BraodBand 2.5 GHz, 50 Ohm and 40db");						// set title
		grD->GetXaxis()->SetTitle("Time (s)");		// set title of x-axis
		grD->GetYaxis()->SetTitle(" Amplitude [mV] ");	// set title of y-axis
		grD->Draw("AL");
		//		gui->Getosccanvas()->Update();
		gui->Getosccanvas()->Update();

		//TLegend *pieleg = gr6->MakeLegend();
		// pieleg->SetY1(.56); pieleg->SetY2(.86);
*/

	      }


	    //  cout << "control alpha" << qe << " " << ECHARGE << endl;

	    char qestring[20];  // stack-allocated: no leak, correct sizeof
	    snprintf(qestring, 20, "%.1lf", qe/(1000.*ECHARGE));
	    char qhstring[20];
	    snprintf(qhstring, 20, "%.1lf", qh/(1000.*ECHARGE));
	    char qehstring[20];
	    snprintf(qehstring, 20, "%.1lf", qeh/(1000*ECHARGE));
	    char qegstring[20];
	    snprintf(qegstring, 20, "%.1lf", qeg/(1000*ECHARGE));
	    char qhgstring[20];
	    snprintf(qhgstring, 20, "%.1lf", qhg/(1000*ECHARGE));
	    char qehgstring[20];
	    snprintf(qehgstring, 20, "%.1lf", qehg/(1000*ECHARGE));
	    char qetotstring[20];
	    snprintf(qetotstring, 20, "%.1lf", qetot/(1000*ECHARGE));
	    char qhtotstring[20];
	    snprintf(qhtotstring, 20, "%.1lf", qhtot/(1000*ECHARGE));
	    char qtotstring[20];
	    snprintf(qtotstring, 20, "%.1lf", qtot/(1000*ECHARGE));
	    char ethetastring[20];
	    snprintf(ethetastring, 20, "%.2lf", theta1*180/M_PI);
	    char hthetastring[20];
	    snprintf(hthetastring, 20, "%.2lf", theta2*180/M_PI);

	    //gui->SetQLabel(qestring,qhstring,qehstring,qegstring,qhgstring,qehgstring);	// Update Labels in gui
	    gui->SetQLabel(qestring,qhstring,qehstring,qegstring,qhgstring,qehgstring,qetotstring,qhtotstring,qtotstring);
	    gui->SetAngleLabel(ethetastring,hthetastring);

	    //	    std::stringstream ss2;
	    gui->Getosccanvas()->Update();
	    gui->Getcanvasp()->Update();

	    ss2.str("");
	    gui->GetCalculatingLabel()->SetTitle("Done !");
	    ss2 << "Done: Current = 0 at Time = "<< IMax*TIMEUNIT*1e9 << " ns " ;
	    gui->GetCalculatingLabel()->SetBackgroundColor(0x00ff00);

	    gui->GetCalculatingLabel()->SetTitle("Done.");
	    gui->GetCalculatingLabel()->SetTitle(ss2.str().c_str()); // update progess label title
	    // cout << "Done: " << ss2.str().c_str() << endl;


	  }//end if batchon=false


	// CLEAN:
	// close the event output file

	//	if(gui->GetFileNameOn())
	// {
	    //	    cout << " here" << endl;
	//   fclose(pfile);
	    //	    fclose(pfileTW);
	// }

	delete[] Density_e;
	delete[] Density_h;

	delete[] electric_field_e;
	delete[] electric_field_h;


	delete bb1;
	delete bb2;
	delete bb3;

	delete[] itotQ;
	delete[] ihQ;
	delete[] ieQ;
	delete[] ihgQ;
	delete[] iegQ;

	delete[] q;
	delete[] itot;
	delete[] ih;
	delete[] ie;
	delete[] ihg;
	delete[] ieg;
	delete[] ietot;
	delete[] ihtot;
	delete[] VoscGraph;
	delete[] BBGraph;
	delete[] qtot_sh;

	//delete[] tempdf1;

	for (int i = 0; i < (pot.GetYMAX()); i++)
	  delete[] tempdf1[i]; //delete Field
	delete[] tempdf1;


	//delete[] tempdf2;

	for (int i = 0; i < (pot.GetYMAX()); i++){
           if (tempdf2[i] != NULL) delete[] tempdf2[i]; //delete Field
	}

	delete[] tempdf2;


	delete[] qSh;
	delete[] qSh_Norm_sh;	// were leaked at every event
	delete[] qSh_Norm_BB;
	delete[] ShaperOut_Q;
	delete[] ShaperOut_V;
	delete[] PreAmp_Q;
	delete[] ShaperOut_der;
	delete[] BBGraph_der;
	delete[] Iout;
	delete[] Vout_scope;
	delete[] Iout_C50;
	delete[] Iout_CSA;
	delete[] Iout_BB_RC;
	delete[] CSAOut;
	delete xi;

	/*	grSh->Delete();
	grD->Delete();
	gr6->Delete();
	gr5->Delete();
	gr4->Delete();
	gr3->Delete();
	gr2->Delete();
	gr1->Delete();
	gr->Delete();
*/


}

Carriers::~Carriers() {
}
