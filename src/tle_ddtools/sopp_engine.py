from sopp.sopp import Sopp
from sopp.config.builder import ConfigurationBuilder
from sopp.models.core import FrequencyRange
from sopp.filtering.presets import (filter_name_regex, filter_name_does_not_contain, filter_orbit_is,
                                    filter_frequency, filter_name_contains)
from sopp.models.ground.receiver import Receiver
from datetime import timedelta
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from numpy import argmax, array
from argparse import Namespace


MIN_TRACK_POINTS = 5  # Raw tracks shorter than this are too short to be of interest


def main(start,
         duration_min,
         ra=12,
         dec=40,
         satname=None,
         tle_file='tle/active.csv',
         frequency_MHz=None,
         bandwidth_MHz=20.0,
         az_limit_deg=[-360, 360],
         el_limit_deg=0.0,
         ftype='horizon',
         orbit_type=None,
         exclude=False,
         contains='DTC',
         time_resolution_sec=2,
         beamwidth_deg=10.0,
         verbose=False,
         number_of_rows_to_show=10,
         row_cadence_sec=60.0,
         show_plots=False):
    """
    Parameters
    ----------
    start : interpretable by astropy Time
        Time to start observation
    duration_min : float
        Duration in minutes
    satname : str or None
        If str, only include satellites whose name matches this regex (None means no filter on name)
    tle_file : str
        Name of tle file to use
    ra : str or float as recognized by SOPP
        If ftype == 'beam', RA of observation
    dec : str or float as recognized by SOPP
        If ftype == 'beam', declination of observation
    frequency_MHz : float or None
        Frequency in MHz; if set, satellites are filtered on frequency overlap
    bandwidth_MHz : float
        Bandwidth in MHz
    az_limit_deg : list of float
        Az limits in degrees
    el_limit_deg : float
        Elevation limit in degrees
    ftype : str
        'horizon' or 'beam'
    orbit_type : str or None
        All, GEO, MEO, LEO, other
    exclude : str or False
        If str, only allow if string not in name
    contains : str or False
        If str, only allow if string is in name
    time_resolution_sec : int
        Time resolution in seconds
    beamwidth_deg : float
        Desired size of beam FWHM in deg to include if ftype == 'beam'
    observatory : str, dict
        If str, use a known observatory, if dict use those parameters
        CURRENTLY IGNORED!!!
    verbose : bool
        If True, print the configuration and an ephemeris table per event
    number_of_rows_to_show : int
        Number of rows to show in each ephemeris table (verbose only)
    row_cadence_sec : float
        Cadence of ephemeris table rows in seconds (verbose only)
    show_plots : bool
        If True, plot az/el and time trajectories

    Returns
    -------
    dict
        {srcname: [Namespace(az, el, time, distance, ra, dec), ...]}

    """
    tracks = {}

    # Observation Window
    duration = timedelta(minutes=duration_min)
    starttime = Time(start).to_datetime()
    stoptime = starttime + duration

    builder = (
        ConfigurationBuilder()
        .set_facility(
            latitude=40.8178049,
            longitude=-121.4695413,
            elevation=1019.0,
            name='HCRO',
            receiver=Receiver(beamwidth=beamwidth_deg)
        )
        .set_runtime_settings(
            concurrency_level=4,
            time_resolution_seconds=time_resolution_sec,
            min_altitude=el_limit_deg,
        )
        .set_time_window(
            begin=starttime,
            end=stoptime
        )
        .set_frequency_range(
            bandwidth=bandwidth_MHz,
            frequency=frequency_MHz
        )
        .set_observation_target(
            declination=dec,
            right_ascension=ra
        )
        .load_satellites(tle_file=tle_file)
    )
    # Only add the filters that were actually requested
    # if ra is not None and dec is not None:
    #     builder.set_observation_target(
    #         declination=dec,
    #         right_ascension=ra
    #     )
    if frequency_MHz is not None:
        builder.add_filter(filter_frequency(FrequencyRange(bandwidth=bandwidth_MHz, frequency=frequency_MHz)))
    if satname:
        builder.add_filter(filter_name_regex(satname))
    if contains:
        builder.add_filter(filter_name_contains(contains))
    if exclude:
        builder.add_filter(filter_name_does_not_contain(exclude))
    if orbit_type:
        builder.add_filter(filter_orbit_is(orbit_type))
    config = builder.build()

    location = EarthLocation(lat=config.reservation.facility.coordinates.latitude*u.deg,
                             lon=config.reservation.facility.coordinates.longitude*u.deg,
                             height=config.reservation.facility.elevation*u.m)
    # Determine Satellite Interference
    sopp = Sopp(config)

    events = sopp.get_satellites_above_horizon() if ftype == 'horizon' else sopp.get_satellites_crossing_main_beam()

    if verbose:
        print('\nFinding satellite interference events for:\n')
        print(f'Facility: {config.reservation.facility.name}')
        print(f'Location: {config.reservation.facility.coordinates} at elevation '
              f'{config.reservation.facility.elevation}')
        print(f'Observation frequency: {config.reservation.frequency.frequency} MHz')
        if ftype == 'beam':
            print(f'Observing celestial object at: '
                  f'Right Ascension: {config.reservation.observation_target.right_ascension} '
                  f'Declination: {config.reservation.observation_target.declination}')

    ########################################################################
    print(f'There are {len(events)} satellite interference events during {starttime.isoformat()} - {stoptime.isoformat()}')

    jcadence = max(1, int(row_cadence_sec / time_resolution_sec))
    starlinks = {'checked': 0, 'found': 0}
    if show_plots:
        import matplotlib.pyplot as plt

    for i, window in enumerate(events, start=1):
        is_starlink = 'starlink' in window.satellite.name.lower()
        if is_starlink:
            starlinks['checked'] += 1
        if len(window.azimuth) < MIN_TRACK_POINTS:
            continue
        srcname = window.satellite.name.replace(' ','').replace('[', '').replace(']', '').replace('-', '')
        sat = Namespace(source=f"{srcname}{i}", az=[], el=[], time=[], distance=[])
        table_data = []

        # Get portions of track within az/el limits
        for j in range(len(window.azimuth)):
            if window.azimuth[j] < az_limit_deg[0] or window.azimuth[j] > az_limit_deg[1]:
                continue
            sat.az.append(window.azimuth[j])
            sat.el.append(window.altitude[j])
            sat.time.append(window.times[j])
            sat.distance.append(window.distance_km[j] * 1000.0)  # m
            if verbose and len(table_data) < number_of_rows_to_show and not (j % jcadence):
                table_data.append([window.times[j].strftime('%Y-%m-%dT%H:%M:%S.%f'),
                                   f"{window.azimuth[j]:0.3f}", f"{window.altitude[j]:0.3f}"])
        if len(sat.az) < 2:  # Nothing (useful) left inside the az limits
            continue
        if is_starlink:
            starlinks['found'] += 1

        srcname = window.satellite.name.replace(' ', '').replace('[', '').replace(']', '').replace('-', '')
        sat.time = Time(sat.time, format='datetime')
        sat.az = array(sat.az) * u.deg
        sat.el = array(sat.el) * u.deg
        sat.imax = argmax(sat.el)
        sat.distance = array(sat.distance) * u.m
        sky = SkyCoord(alt=sat.el, az=sat.az, obstime=sat.time, frame='altaz', location=location)
        sat.ra = sky.gcrs.ra
        sat.dec = sky.gcrs.dec
        tracks.setdefault(srcname, [])
        tracks[srcname].append(sat)

        if verbose:
            from tabulate import tabulate
            print(f'\nSatellite interference event #{i}:')
            print(f'Satellite: {window.satellite.name}')
            print('Orbits/day:  ', window.satellite.tle_information.mean_motion.value * 240.0)
            if frequency_MHz is not None:
                print('Frequency information:  ', window.satellite.frequency, frequency_MHz)
            print(tabulate(table_data))
        if show_plots:
            az, el = sat.az.value, sat.el.value
            plt.figure('AzEl Trajectory')
            plt.plot(az, el)
            plt.arrow(az[-2], el[-2], az[-1]-az[-2], el[-1]-el[-2], head_width=2)
            plt.figure('Time Trajectory')
            plt.plot(sat.time.datetime, az)
            plt.plot(sat.time.datetime, el, '--')

    if starlinks['checked']:
        print(f"Starlink events: {starlinks['found']} out of {starlinks['checked']} "
              f"({100.0*starlinks['found']/starlinks['checked']:.1f}%)")
    if show_plots:
        plt.figure('AzEl Trajectory')
        plt.xlabel('Az [deg]')
        plt.ylabel('El [deg]')
        plt.grid()
        plt.figure('Time Trajectory')
        plt.xlabel('UTC')
        plt.ylabel('Az/El [deg]')
        plt.grid()
        plt.show()

    return tracks
