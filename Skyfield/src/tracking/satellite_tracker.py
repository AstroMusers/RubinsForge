import numpy as np
import time
from astropy import units as u
from satellite_photometry import guarded_callback
from trail_recording import topocentric_altaz, within_observer_range
from ..utils.calculations import point_brightness_calculation
from ..satellites import starlink_sat
import lumos.calculator
import lumos.conversions

_POSITION_FIELDS = ('alt', 'az', 'height', 'topocentric', 'time', 'satellite_name')

class SatelliteTracker:
    def __init__(self):
        # Current satellite position (accessible globally until redefined)
        for field in _POSITION_FIELDS:
            setattr(self, f'current_{field}', None)
        
        # Previous satellite position (ti-1)
        for field in _POSITION_FIELDS:
            setattr(self, f'previous_{field}', None)
        
        # Position history for analysis
        self.position_history = []
    
    def _update_positions(self, satal, sataz, sat_height, topocentric, ti, satellite_name):
        """
        Internal method to update current and previous positions
        """
        # Move current to previous
        for field in _POSITION_FIELDS:
            setattr(self, f'previous_{field}', getattr(self, f'current_{field}'))
        
        # Update current
        self.current_alt = satal.degrees
        self.current_az = sataz.degrees
        self.current_height = sat_height.to(u.m).value
        self.current_topocentric = topocentric
        self.current_time = ti
        self.current_satellite_name = satellite_name

    def _observe_position(self, starlink, rubin_obs, ti):
        topocentric, satal, sataz, sat_height = topocentric_altaz(starlink, rubin_obs, ti)
        self._update_positions(satal, sataz, sat_height, topocentric, ti, starlink.name)
        return topocentric, sat_height

    def trail_event(self, starlink, rubin_obs, ti, sat_t, sat_al, sat_az, sat_hght):
        """
        Modified trail_event that stores current and previous positions
        """
        def calculate():
            topocentric, sat_height = self._observe_position(starlink, rubin_obs, ti)
            
            if within_observer_range(sat_height):
                sat_al.append(self.current_alt)
                sat_az.append(self.current_az)
                sat_hght.append(self.current_height)
                sat_t.append(ti)
                
                # Store in history
                self.position_history.append({
                    'alt': self.current_alt,
                    'az': self.current_az,
                    'height': self.current_height,
                    'time': ti,
                    'satellite': starlink.name,
                    'topocentric': topocentric
                })
                
                return topocentric
            return None
        return guarded_callback(calculate, clock=lambda: time.time())
    
    def point_trail_event(self, starlink, rubin_obs, ti):
        """
        Modified point_trail_event that stores current and previous positions
        """
        def calculate():
            topocentric, sat_height = self._observe_position(starlink, rubin_obs, ti)
            
            if within_observer_range(sat_height):
                return topocentric
            return None
        return guarded_callback(calculate, clock=lambda: time.time())
    
    def _brightness_calculation_for_position(self, position, rubinobs_astr, sun):
        altitude = getattr(self, f'{position}_alt')
        if altitude is None:
            raise ValueError(f"No {position} satellite position available.")
        return point_brightness_calculation(
            rubinobs_astr, getattr(self, f'{position}_time'), sun,
            [altitude], [getattr(self, f'{position}_az')], getattr(self, f'{position}_height')
        )

    def brightness_calculation_current(self, rubinobs_astr, sun):
        """Calculate brightness using current satellite position."""
        return self._brightness_calculation_for_position('current', rubinobs_astr, sun)
    
    def brightness_calculation_previous(self, rubinobs_astr, sun):
        """Calculate brightness using previous satellite position."""
        return self._brightness_calculation_for_position('previous', rubinobs_astr, sun)
    
    def calculate_angular_velocity(self):
        """
        Calculate angular velocity between previous and current positions
        Returns velocity in arcsec/second
        """
        if self.previous_alt is None or self.current_alt is None:
            return None
        
        from ..utils.calculations import manual_angular_separation
        # Check if both times exist (correct way for Skyfield Time objects)
        if self.previous_time is None or self.current_time is None:
            return None       
        
        # Calculate angular separation
        separation_arcsec = manual_angular_separation(
            self.previous_az, self.previous_alt,
            self.current_az, self.current_alt
        )
        
        # Calculate time difference using Skyfield Time methods
        try:
            time_diff = (self.current_time.utc_datetime() - self.previous_time.utc_datetime()).total_seconds()
            if time_diff > 0:
                return separation_arcsec / time_diff
            else:
                return None
        except Exception as e:
            print(f"Error calculating time difference: {e}")
            return None
    
    def _get_position(self, position):
        return {name: getattr(self, f'{position}_{name}') for name in _POSITION_FIELDS}

    def get_current_position(self):
        """Get current satellite position."""
        return self._get_position('current')
    
    def get_previous_position(self):
        """Get previous satellite position (ti-1)."""
        return self._get_position('previous')
    
    def get_both_positions(self):
        """
        Get both current and previous positions
        """
        return {
            'current': self.get_current_position(),
            'previous': self.get_previous_position()
        }
    
    def has_previous_position(self):
        """Check if previous position is available"""
        return self.previous_alt is not None
    
    def has_current_position(self):
        """Check if current position is available"""
        return self.current_alt is not None
    
    def has_both_positions(self):
        """Check if both current and previous positions are available"""
        return self.has_current_position() and self.has_previous_position()
    
    def get_position_history(self):
        """Get full position history"""
        return self.position_history
    
    def clear_history(self):
        """Clear position history"""
        self.position_history = []
    
    def _reset_position(self, position):
        for name in _POSITION_FIELDS:
            setattr(self, f'{position}_{name}', None)

    def reset_current_position(self):
        """Reset current position to None"""
        self._reset_position('current')
    
    def reset_previous_position(self):
        """Reset previous position to None"""
        self._reset_position('previous')
    
    def reset_all_positions(self):
        """Reset both current and previous positions"""
        self.reset_current_position()
        self.reset_previous_position()
    
    def _altitude_azimuth(self, position):
        altitude = getattr(self, f'{position}_alt')
        if altitude is None:
            return None, None
        return altitude, getattr(self, f'{position}_az')

    def get_altitude_azimuth(self):
        """Quick access to current alt/az"""
        return self._altitude_azimuth('current')
    
    def get_previous_altitude_azimuth(self):
        """Quick access to previous alt/az"""
        return self._altitude_azimuth('previous')

    def _height_km(self, position):
        height = getattr(self, f'{position}_height')
        return None if height is None else height / 1000.0
    
    def get_height_km(self):
        """Get current height in kilometers"""
        return self._height_km('current')
    
    def get_previous_height_km(self):
        """Get previous height in kilometers"""
        return self._height_km('previous')
    
    def print_current_status(self):
        """Print current satellite status"""
        if self.current_alt is None:
            print("No current satellite position available")
        else:
            print(f"Current satellite: {self.current_satellite_name}")
            print(f"  Current: Alt={self.current_alt:.2f}°, Az={self.current_az:.2f}°, Height={self.get_height_km():.1f}km")
            
            if self.previous_alt is not None:
                print(f"  Previous: Alt={self.previous_alt:.2f}°, Az={self.previous_az:.2f}°, Height={self.get_previous_height_km():.1f}km")
                
                velocity = self.calculate_angular_velocity()
                if velocity:
                    print(f"  Angular velocity: {velocity:.2f} arcsec/s")
            else:
                print("  No previous position available")
    
    @staticmethod
    def find_satellites_up(satellites, observer, start_time, end_time, altitude_degrees=30.0, check_sunlit=True, eph=None, return_periods=False):
        """
        Find satellites that are above horizon and optionally sunlit during time period
        
        Parameters:
        -----------
        satellites : list
            List of Skyfield satellite objects
        observer : Skyfield observer position
            Observer position (e.g., rubin_obs)
        start_time : Skyfield time
            Start time for checking
        end_time : Skyfield time  
            End time for checking
        altitude_degrees : float
            Minimum altitude in degrees (default 30.0)
        check_sunlit : bool
            Whether to check if satellite is sunlit (default True)
        eph : Skyfield ephemeris
            Ephemeris for sunlit check (required if check_sunlit=True)
        return_periods : bool
            If True, return detailed period information for each satellite
            
        Returns:
        --------
        If return_periods=False:
            list : Satellites that meet the criteria
        If return_periods=True:
            tuple : (satellites_up, satellite_periods)
                satellites_up: list of satellites
                satellite_periods: dict with satellite -> period info
        """
        from ..utils.utils import find_satellites_up as _find_satellites_up
        return _find_satellites_up(
            satellites,
            observer,
            start_time,
            end_time,
            altitude_degrees=altitude_degrees,
            check_sunlit=check_sunlit,
            eph=eph,
            return_periods=return_periods
        )
    
    @staticmethod
    def find_satellites_up_simple(satellites, observer, check_time, altitude_degrees=30.0, check_sunlit=True, eph=None):
        """
        Simplified version - check satellites at a single time point
        
        Parameters:
        -----------
        satellites : list
            List of Skyfield satellite objects
        observer : Skyfield observer position
        check_time : Skyfield time
            Time to check satellite positions
        altitude_degrees : float
            Minimum altitude in degrees
        check_sunlit : bool
            Whether to check if satellite is sunlit
        eph : Skyfield ephemeris
            Ephemeris for sunlit check
            
        Returns:
        --------
        list : Satellites above horizon (and sunlit if requested)
        """
        from ..utils.utils import find_satellites_up_simple as _find_satellites_up_simple
        return _find_satellites_up_simple(
            satellites,
            observer,
            check_time,
            altitude_degrees=altitude_degrees,
            check_sunlit=check_sunlit,
            eph=eph
        )
    
    @staticmethod
    def get_satellite_count_info(satellites, observer, check_time, altitude_degrees=30.0, eph=None):
        """
        Get detailed count information about satellites
        
        Returns:
        --------
        dict : Satellite counts and statistics
        """
        from ..utils.utils import get_satellite_count_info as _get_satellite_count_info
        return _get_satellite_count_info(
            satellites,
            observer,
            check_time,
            altitude_degrees=altitude_degrees,
            eph=eph
        )
    
    @staticmethod
    def is_time_in_periods(check_time, periods):
        """
        Check if a time falls within any of the given periods
        
        Parameters:
        -----------
        check_time : Skyfield time
            Time to check
        periods : list of tuples
            List of (start_time, end_time) tuples
            
        Returns:
        --------
        bool : True if time falls within any period
        """
        from ..utils.utils import is_time_in_periods as _is_time_in_periods
        return _is_time_in_periods(check_time, periods)
