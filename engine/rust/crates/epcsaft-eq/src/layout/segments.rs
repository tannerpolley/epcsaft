use super::*;
impl Layout {
    /// Extend an already admitted physical declaration. Its pin, balance
    /// and mode equations remain in their original order.
    pub(crate) fn extend_path(&mut self, released: &[Coordinate], ties: usize) -> Result<()> {
        require(
            released.len() == ties + 1,
            "path requires one independent section",
        )?;
        for &col in released {
            require(self.column(col).is_none(), "duplicate path coordinate")?;
            if let Coordinate::Amount(i) = col {
                self.phases[i].amount = Some(self.primal_size);
            }
            self.columns.insert(self.primal_size, col);
            self.primal_size += 1;
        }
        for p in &mut self.phases {
            if let Some(j) = &mut p.charge_dual {
                *j += released.len();
            }
        }
        // Keep the public RowKind name for local continuation equations.
        // The dedicated indices distinguish ties from the free section.
        self.ties = self.rows.len()..self.rows.len() + ties;
        self.section = Some(self.ties.end);
        for index in 0..ties {
            self.rows.push(Row {
                kind: RowKind::EnvelopeCondition,
                phase: 0,
                index,
            });
        }
        self.rows.push(Row {
            kind: RowKind::EnvelopeCondition,
            phase: 0,
            index: ties,
        });
        self.feasibility = true;
        require(self.unknown_count() == self.rows.len(), "non-square path")
    }
}

impl Layout {
    /// Remove one free amount and the section together. The existing
    /// normalization or solid affinity remains a defining equation.
    pub(crate) fn boundary_pin(&mut self, col: Coordinate) -> Result<usize> {
        let j = self
            .column(col)
            .ok_or_else(|| DeclaredError::InvalidInput("missing free amount".into()))?;
        require(
            matches!(col, Coordinate::Amount(_) | Coordinate::SolidAmount(_))
                && self.section == Some(self.rows.len() - 1),
            "invalid boundary pin",
        )?;
        self.rows.pop();
        self.section = None;
        self.columns.remove(j);
        self.primal_size -= 1;
        let shift = |v: usize| v - usize::from(v > j);
        for p in &mut self.phases {
            p.composition = shift(p.composition.start)..shift(p.composition.end);
            p.amount = p.amount.filter(|&i| i != j).map(shift);
            p.volume = p.volume.map(shift);
            p.charge_dual = p.charge_dual.map(shift);
        }
        Ok(j)
    }
}
