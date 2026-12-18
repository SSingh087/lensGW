from numpy import array, atleast_1d, float64, max as np_max, sqrt
from lensGW.utils.utils import eval_Einstein_radius
from lensGW.solver.images import microimages


class lens_waveform_model():

    @staticmethod
    def eval_param(source_ra, source_dec, lens_ra, lens_dec,
                   zS, zL, mL, lens_model_list, optim):
        """
        Finds lensed images for the given set of parameters, for one lens or for several
        point-mass lenses at the same redshift (multi-lens, e.g. a binary lens).

        All angular positions are in units of Einstein radii: the source position is in units of
        the Einstein radius of the *total* lens mass, and each lens position is in units of the
        Einstein radius of that lens' own mass. Internally everything is solved in scaled units,
        with the Einstein radius of the total mass as scale factor.

        :param source_ra: Right ascension of the source of GW (Einstein radii of the total mass)
        :type source_ra: float
        :param source_dec: Declination of the source of GW (Einstein radii of the total mass)
        :type source_dec: float
        :param lens_ra: Right ascension of the lens(es) (own Einstein radii)
        :type lens_ra: array
        :param lens_dec: Declination of the lens(es) (own Einstein radii)
        :type lens_dec: array
        :param mL: lens mass(es), one entry per lens
        :type mL: float or array
        :param zL: lens redshift
        :type zL: float
        :param zS: source redshift
        :type zS: float
        :param lens_model_list: names of the lens profiles, one per lens (lenstronomy names)
        :type lens_model_list: list of strings
        :param optim: For optimization of search algorithm
        :type optim: Bool

        :returns: image right ascensions, image declinations (both in scaled units), the lens
                  kwargs list and the solver kwargs (which hold the *ScaleFactor*). Images are
                  None if none were found.
        """
        mL, lens_ra, lens_dec = (atleast_1d(array(x, dtype=float64)) for x in (mL, lens_ra, lens_dec))
        n = len(mL)

        if n == 0:
            raise ValueError("at least one lens mass is required")
        if not (len(lens_ra) == len(lens_dec) == len(lens_model_list) == n):
            raise ValueError("mL, lens_ra, lens_dec and lens_model_list must have the same length "
                             "(got {0}, {1}, {2}, {3})".format(n, len(lens_ra), len(lens_dec), len(lens_model_list)))

        if n == 1:
            thetaE_PM = eval_Einstein_radius(zL, zS, mL[0])
            kwargs_lens_list = [{'center_x': lens_ra[0], 'center_y': lens_dec[0], 'theta_E': thetaE_PM/thetaE_PM}]
            solver_kwargs = {'Scaled'           : True,  # indicate that the input is in scaled units
                             'ScaleFactor'      : thetaE_PM,  # and the scale factor
                             'SearchWindowMacro': 4*thetaE_PM/thetaE_PM,
                             'SearchWindow'     : 4*thetaE_PM/thetaE_PM,
                             'OnlyMacro'        : 'True',
                             'Optimization'     : optim}

            Img_ra, Img_dec, pixel_width = microimages(source_ra=source_ra,
                                                       source_dec=source_dec,
                                                       lens_model_list=lens_model_list,
                                                       kwargs_lens=kwargs_lens_list,
                                                       **solver_kwargs)
            return Img_ra, Img_dec, kwargs_lens_list, solver_kwargs

        # multi-lens: all the lenses are treated as one macromodel and solved together,
        # in units of the Einstein radius of the total mass
        thetaE_tot = eval_Einstein_radius(zL, zS, mL.sum())
        thetaE_i = array([eval_Einstein_radius(zL, zS, m) for m in mL])

        # lens i sits at (l_i * thetaE_i); in scaled units this is l_i * thetaE_i / thetaE_tot
        scaled_thetaE = thetaE_i/thetaE_tot
        eta0, eta1 = lens_ra*scaled_thetaE, lens_dec*scaled_thetaE
        kwargs_lens_list = [{'center_x': eta0[i], 'center_y': eta1[i], 'theta_E': scaled_thetaE[i]}
                            for i in range(n)]

        # the search window must contain the source, all the lenses and their Einstein rings
        extent = np_max(sqrt(eta0**2 + eta1**2)) + sqrt(source_ra**2 + source_dec**2)
        window = 4*max(1., extent)

        solver_kwargs = {'Scaled'           : True,
                         'ScaleFactor'      : thetaE_tot,
                         'SearchWindowMacro': window,
                         'SearchWindow'     : window,
                         'MacroIndex'       : list(range(n)),
                         'OnlyMacro'        : True,
                         'Optimization'     : optim}

        Img_ra, Img_dec, pixel_width = microimages(source_ra=source_ra,
                                                   source_dec=source_dec,
                                                   lens_model_list=lens_model_list,
                                                   kwargs_lens=kwargs_lens_list,
                                                   **solver_kwargs)
        return Img_ra, Img_dec, kwargs_lens_list, solver_kwargs
