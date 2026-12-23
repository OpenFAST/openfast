#*********************************************************************************************************************************
# LICENSING
# Copyright (C) 2024-2025  National Renewable Energy Laboratory
# Copyright (C) 2025-2026  National Laboratory of the Rockies
#
#    This file is part of openfast_io.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#*********************************************************************************************************************************

import os
import re
from functools import reduce
import operator


def readline_filterComments(f):
    """
    Filter out comments and empty lines from a file

    Args:
    f: file handle

    Returns:
    line: next line in the file that is not a comment or empty.
    Returns '' at end of file.
    """
    read = True
    while read:
        raw_line = f.readline()
        if raw_line == '':  # true EOF: f.readline() returns '' forever past EOF, unlike a blank line which still has '\n'
            return ''
        line = raw_line.strip()
        if len(line)>0:
            if line[0] != '!':
                read = False
    return line

def readline_skipBlank(f):
    """
    Return the next line that is not blank (comment lines are NOT filtered, unlike readline_filterComments).
    Used right before reading a section-separator line, so a stray blank line left in a deck
    (e.g. after a zero-count list) does not get mistaken for the separator.

    Args:
    f: file handle

    Returns:
    line: next line in the file that is not blank (not stripped of trailing content).
    Returns '' at end of file.
    """
    while True:
        raw_line = f.readline()
        if raw_line == '':  # true EOF
            return ''
        if raw_line.strip() != '':
            return raw_line

def readline_ignoreComments(f, char = '#'): # see line 64 in NWTC_IO.f90
    """
    returns line before comment character

    Args:
    f: file handle
    char: comment character

    Returns:
    line: content of next line in the file before comment character
    """

    line = f.readline().strip().split(char)

    return line[0]

def read_array(f,len,split_val=None,array_type=str):
    """
    Read an array of values from a line in a file

    Args:
    f: file handle
    len: number of values to read
    split_val: value to stop reading at
    array_type: type of values to return

    Returns:
    arr: list of values read from the file line with the specified type
    """


    strings = re.split(',| ',f.readline().strip())
    while '' in strings:    # remove empties
        strings.remove('')

    if len is None and split_val is None:
        raise Exception('Must have len or split_val to use read_array')
    
    if len is not None:
        arr = strings[:len]    # select len strings
    else:
        arr =  []
        for s in strings:
            if s != split_val:
                arr.append(s)
            else:
                break

    if array_type==str:
        arr = [ar.replace('"','') for ar in arr]  # remove quotes and commas
    elif array_type==float:
        arr = [float_read(ar) for ar in arr]
    elif array_type==int:
        arr = [int_read(ar) for ar in arr]
    elif array_type==bool:
        arr = [bool_read(ar) for ar in arr]
    else:
        raise Exception(f"read_array with type {str(array_type)} not currently supported")

    return arr

def fix_path(name):
    """ 
    split a path, then reconstruct it using os.path.join 
    
    Args:
    name: path to fix

    Returns:
    new: reconstructed path
    """
    name = re.split("\\|/", name)
    new = name[0]
    for i in range(1,len(name)):
        new = os.path.join(new, name[i])
    return new

def bool_read(text):
    """
    Read a boolean value from a string
    
    Args:
    text: string to read

    Returns:
    True if the string is 'true', False otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        text = text.lower()
        if text == 'true' or text == 't':
            return True
        else:
            return False

def float_read(text):
    """
    Read a float value from a string, with error handling for 'default' values

    Args:
    text: string to read

    Returns:
    float value if the string can be converted, string otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        try:
            return float(text)
        except:
            return str(text)

def int_read(text):
    """
    Read an integer value from a string, with error handling for 'default' values

    Args:
    text: string to read

    Returns:
    int value if the string can be converted, string otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        try:
            return int(text)
        except:
            return str(text)

def quoted_read(text):
    """
    Read a quoted value from a string (i.e. a value between quotes)

    Args:
    text: string to read

    Returns:
    quoted value if the string is quoted, unquoted value otherwise

    """
    if '"' in text:
        return text.split('"')[1]
    elif "'" in text:
        return text.split("'")[1]
    else:
        return text

def auto_format(f, var):
    """
    Error handling for variables with 'Default' options

    args:
    f: file object
    var: variable to write to file

    """
    if isinstance(var, str):
        f.write('{:}\n'.format(var))
    elif isinstance(var, int):
        f.write('{:3}\n'.format(var))
    elif isinstance(var, float):
        f.write('{: 2.15e}\n'.format(var))

def float_default_out(val, trim = False):
    """
    Formatted float output when 'default' is an option

    args:
    val: value to be formatted
    trim: trim the whitespace from the returned value

    returns:
    formatted value
    """
    if type(val) is float:
        if trim:
            return '{:.4f}'.format(val)
        else:
            return '{: 22f}'.format(val)
    else:
        if trim:
            return '{:}'.format(val)
        else:
            return '{:<22}'.format(val)

def int_default_out(val, trim = False):
    """
    Formatted int output when 'default' is an option

    args:
    val: value to be formatted
    trim: trim the whitespace from the returned value

    returns:
    formatted value
    """
    if type(val) is float:
        if trim:
            return '{:d}'.format(int(val))
        else:
            return '{:<22d}'.format(int(val))
    else:
        if trim:
            return '{:}'.format(val)
        else:
            return '{:<22}'.format(val)

def get_dict(vartree, branch):
    """
    Given a list of nested dictionary keys, return the dictionary at that point

    args:
    vartree: dictionary to search
    branch: list of keys to search

    returns:
    dictionary at the specified branch
    """
    return reduce(operator.getitem, branch, vartree)
