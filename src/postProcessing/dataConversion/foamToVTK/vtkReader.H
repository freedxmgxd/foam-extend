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

Class
    Foam::internalWriter

Description
    Write fields (internal).

Author
    Marko Horvat, Wikki Ltd.

SourceFiles
    internalWriter.C
    internalWriterTemplates.C

\*---------------------------------------------------------------------------*/

#ifndef vtkReader_H
#define vtkReader_H

#include "scalar.H"
#include "scalarField.H"
#include "vector.H"
#include "vectorField.H"
#include "List.H"
#include "word.H"
#include "HashTable.H"
#include "pointField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class vtkReader Declaration
\*---------------------------------------------------------------------------*/

class vtkReader
{
    // Private data

        //- File name
        fileName file_;

        //- Number of cells
        label nCells_;

        //- Number of points
        label nPoints_;

        //- Scalar fields
        HashTable<scalarField> scalarFields_;

        //- Vector fields
        HashTable<vectorField> vectorFields_;

        //- Mesh points
        pointField points_;


    // Private Member functions
    
        //- Read one FIELD entry
        void readField
        (
            std::ifstream& is,
            const label fieldNumber
        );

    
public:

    // Constructors

        //- Construct from file name
        explicit vtkReader(const fileName& file);


    // Member Functions

        //- Read the VTK file
        void read();


        //- Does a scalar field exist?
        bool hasScalarField(const word& name) const;

        //- Does a vector field exist?
        bool hasVectorField(const word& name) const;

        //- Return scalar field
        const scalarField& readScalarField(const word& name) const;

        //- Return vector field
        const vectorField& readVectorField(const word& name) const;

        //- Return type wrapper
        template<class Type>
        const Field<Type>& readField(const word& name) const;

        //- Return all scalar fields
        const HashTable<scalarField>& readScalarFields() const
        {
            return scalarFields_;
        }

        //- Return all vector fields
        const HashTable<vectorField>& readVectorFields() const
        {
            return vectorFields_;
        }

        //- Return mesh points
        const pointField& readPoints() const
        {
            return points_;
        }

        //- Number of cells
        label nCells() const
        {
            return nCells_;
        }

        //- Number of cells
        label nPoints() const
        {
            return nPoints_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
