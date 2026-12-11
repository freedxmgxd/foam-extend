/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     5.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "vtkReader.H"
#include "IOstreams.H"
#include "error.H"
#include "vector.H"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

// * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * * //

Foam::vtkReader::vtkReader
(
    const fileName& file
)
:
    file_(file),
    nCells_(0),
    nPoints_(0),
    scalarFields_(),
    vectorFields_(),
    points_()
{}


// * * * * * * * * * * * * Private Member Functions * * * * * * * * * * * * //

void Foam::vtkReader::readField
(
    std::ifstream& is,
    const label fieldNumber
)
{
    std::string line;

    // Find the next non-empty line
    do
    {
        if (!std::getline(is, line))
        {
            FatalErrorInFunction
                << "Unexpected end of file while reading field "
                << fieldNumber
                << exit(FatalError);
        }
    }
    while
    (
        line.find_first_not_of(" \t\r\n")
            == std::string::npos
    );

    std::istringstream iss(line);
    std::string name;
    label nComponents;
    label nTuples;
    std::string dataType;
    iss >> name
        >> nComponents
        >> nTuples
        >> dataType;

    if (name.empty())
    {
        FatalErrorInFunction
            << "Invalid VTK FIELD entry: "
            << line
            << exit(FatalError);
    }

    if (nTuples != nCells_)
    {
        FatalErrorInFunction
            << "Field '" << name << "' contains "
            << nTuples
            << " tuples, but CELL_DATA contains "
            << nCells_
            << " cells."
            << exit(FatalError);
    }

    // Scalar field
    if (nComponents == 1)
    {
        scalarField values(nTuples);
        for (label i = 0; i < nTuples; ++i)
        {
            if (!(is >> values[i]))
            {
                FatalErrorInFunction
                    << "Error reading scalar field '"
                    << name
                    << "' at VTK cell "
                    << i
                    << exit(FatalError);
            }
        }

        scalarFields_.set
        (
            word(name),
            values
        );
        return;
    }


    // Vector field
    if (nComponents == 3)
    {
        vectorField values(nTuples);
        for (label i = 0; i < nTuples; ++i)
        {
            scalar x;
            scalar y;
            scalar z;
            if (!(is >> x >> y >> z))
            {
                FatalErrorInFunction
                    << "Error reading vector field '"
                    << name
                    << "' at VTK cell "
                    << i
                    << exit(FatalError);
            }
            values[i] = vector(x, y, z);
        }

        vectorFields_.set
        (
            word(name),
            values
        );
        return;
    }

    FatalErrorInFunction
        << "Field '" << name << "' has "
        << nComponents
        << " components. Only scalar and vector fields "
        << "are supported."
        << exit(FatalError);
}


// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * //

void Foam::vtkReader::read()
{
    scalarFields_.clear();
    vectorFields_.clear();
    nCells_ = 0;

    std::ifstream is(file_.c_str());

    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open VTK file: "
            << file_
            << exit(FatalError);
    }

    // Header
    std::string line;

    if (!std::getline(is, line))
    {
        FatalErrorInFunction
            << "Empty VTK file: "
            << file_
            << exit(FatalError);
    }

    if (line.find("# vtk DataFile") != 0)
    {
        FatalErrorInFunction
            << "File does not appear to be a legacy VTK file: "
            << file_
            << exit(FatalError);
    }

    // Title
    if (!std::getline(is, line))
    {
        FatalErrorInFunction
            << "Missing VTK title"
            << exit(FatalError);
    }

    // ASCII/BINARY
    if (!std::getline(is, line))
    {
        FatalErrorInFunction
            << "Missing VTK format"
            << exit(FatalError);
    }

    if (line.find("ASCII") == std::string::npos)
    {
        FatalErrorInFunction
            << "Only ASCII VTK files are supported."
            << exit(FatalError);
    }

    // DATASET
    if (!std::getline(is, line))
    {
        FatalErrorInFunction
            << "Missing DATASET"
            << exit(FatalError);
    }

    if
    (
        line.find("DATASET UNSTRUCTURED_GRID")
        == std::string::npos
    )
    {
        FatalErrorInFunction
            << "Expected DATASET UNSTRUCTURED_GRID"
            << exit(FatalError);
    }

    // Locate POINTS
    bool foundPoints = false;
    while (std::getline(is, line))
    {
        std::istringstream iss(line);
        std::string keyword;
        iss >> keyword;
        if (keyword == "POINTS")
        {
            label totalPoints;
            std::string dataType;
            iss >> totalPoints >> dataType;
            points_.setSize(totalPoints);
            for (label pointI = 0; pointI < totalPoints; ++pointI)
            {
                scalar x, y, z;

                is >> x >> y >> z;
                points_[pointI] = point(x, y, z);
            }

            std::getline(is, line);
            nPoints_ = totalPoints;
            foundPoints = true;
            break;
        }
    }

    if (!foundPoints)
    {
        FatalErrorInFunction
            << "Could not find POINTS section in "
            << file_
            << exit(FatalError);
    }

    // Locate CELLS
    bool foundCells = false;
    while (std::getline(is, line))
    {
        std::istringstream iss(line);
        std::string keyword;
        iss >> keyword;

        if (keyword == "CELLS")
        {
            label totalCells;
            label totalEntries;

            iss >> totalCells
                >> totalEntries;

            nCells_ = totalCells;
            foundCells = true;
            break;
        }
    }

    if (!foundCells)
    {
        FatalErrorInFunction
            << "Could not find CELLS section in "
            << file_
            << exit(FatalError);
    }

    // Find CELL_DATA
    bool foundCellData = false;
    while (std::getline(is, line))
    {
        std::istringstream iss(line);
        std::string keyword;
        iss >> keyword;

        if (keyword == "CELL_DATA")
        {
            label cellDataCount;
            iss >> cellDataCount;

            if (cellDataCount != nCells_)
            {
                FatalErrorInFunction
                    << "CELL_DATA contains "
                    << cellDataCount
                    << " entries, but CELLS contains "
                    << nCells_
                    << exit(FatalError);
            }
            foundCellData = true;
            break;
        }
    }

    if (!foundCellData)
    {
        FatalErrorInFunction
            << "Could not find CELL_DATA section in "
            << file_
            << exit(FatalError);
    }

    // Find FIELD attributes
    bool foundField = false;
    while (std::getline(is, line))
    {
        std::istringstream iss(line);
        std::string keyword;
        iss >> keyword;

        if (keyword == "FIELD")
        {
            std::string attributes;
            label nFields;

            iss >> attributes
                >> nFields;

            if (attributes != "attributes")
            {
                FatalErrorInFunction
                    << "Expected:"
                    << nl
                    << "    FIELD attributes N"
                    << nl
                    << "but found:"
                    << nl
                    << line
                    << exit(FatalError);
            }

            foundField = true;
            // Read all fields
            for (label fieldI = 0; fieldI < nFields; ++fieldI)
            {
                readField(is, fieldI);
            }

            break;
        }
    }

    if (!foundField)
    {
        FatalErrorInFunction
            << "Could not find FIELD attributes in CELL_DATA"
            << exit(FatalError);
    }
}


bool Foam::vtkReader::hasScalarField
(
    const word& name
) const
{
    return scalarFields_.found(name);
}


bool Foam::vtkReader::hasVectorField
(
    const word& name
) const
{
    return vectorFields_.found(name);
}


const Foam::scalarField&
Foam::vtkReader::readScalarField
(
    const word& name
) const
{
    if (!scalarFields_.found(name))
    {
        FatalErrorInFunction
            << "Scalar field '"
            << name
            << "' not found."
            << exit(FatalError);
    }
    return scalarFields_[name];
}


const Foam::vectorField&
Foam::vtkReader::readVectorField
(
    const word& name
) const
{
    if (!vectorFields_.found(name))
    {
        FatalErrorInFunction
            << "Vector field '"
            << name
            << "' not found."
            << exit(FatalError);
    }
    return vectorFields_[name];
}


template<>
const Foam::scalarField&
Foam::vtkReader::readField<Foam::scalar>
(
    const word& name
) const
{
    return readScalarField(name);
}


template<>
const Foam::vectorField&
Foam::vtkReader::readField<Foam::vector>
(
    const Foam::word& name
) const
{
    return readVectorField(name);
}


// ************************************************************************* //
